"""Download only the declared GEO inputs; checkpoint completed files, never images."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import shutil
import time
from pathlib import Path

import requests


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--local", required=True)
    ap.add_argument("--checkpoint", required=True)
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    local, durable = Path(args.local), Path(args.checkpoint)
    local.mkdir(parents=True, exist_ok=True)
    durable.mkdir(parents=True, exist_ok=True)
    with open(args.manifest) as stream:
        entries = list(csv.DictReader(stream))
    started = time.monotonic()

    def download(row):
        dest = local / row["filename"]
        saved = durable / row["filename"]
        expected = int(row["bytes"])
        tick = time.monotonic()
        if not (dest.exists() and dest.stat().st_size == expected):
            if saved.exists() and saved.stat().st_size == expected:
                shutil.copyfile(saved, dest)
            else:
                partial = dest.with_suffix(dest.suffix + ".partial")
                for attempt in range(3):
                    try:
                        offset = partial.stat().st_size if partial.exists() else 0
                        headers = {"Range": f"bytes={offset}-"} if offset else {}
                        with requests.get(
                            row["url"], headers=headers, stream=True, timeout=(30, 180)
                        ) as response:
                            response.raise_for_status()
                            mode = "ab" if offset and response.status_code == 206 else "wb"
                            with partial.open(mode) as stream:
                                for block in response.iter_content(4 * 1024 * 1024):
                                    if block:
                                        stream.write(block)
                        if partial.stat().st_size != expected:
                            raise ValueError(f"Size mismatch: {partial.name}")
                        partial.replace(dest)
                        break
                    except Exception:
                        if attempt == 2:
                            raise
        sha = digest(dest)
        if not (saved.exists() and saved.stat().st_size == expected):
            shutil.copyfile(dest, saved)
        if saved.stat().st_size != expected:
            raise ValueError(f"Checkpoint size mismatch: {saved.name}")
        record = dict(row, sha256=sha, seconds=round(time.monotonic() - tick, 3))
        print(json.dumps(record), flush=True)
        return record

    completed = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        for record in pool.map(download, entries):
            completed.append(record)
    result = {
        "files": completed,
        "total_bytes": sum(int(r["bytes"]) for r in completed),
        "elapsed_seconds": time.monotonic() - started,
    }
    summary = local / "download_complete.json"
    summary.write_text(json.dumps(result, indent=2))
    shutil.copyfile(summary, durable / summary.name)
    print("ALL_REQUIRED_INPUTS_DOWNLOADED", result["total_bytes"], flush=True)


if __name__ == "__main__":
    main()
