"""Count targets directly from all nine raw CosMx transcript files, in chunks."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import time

import numpy as np
import pandas as pd


class HashedStream:
    def __init__(self, stream):
        self.stream = stream
        self.sha = hashlib.sha256()
        self.name = stream.name

    def read(self, size=-1):
        block = self.stream.read(size)
        self.sha.update(block)
        return block


def definitions():
    base = Path("data")
    cal = base / "GSE325587"
    ed = base / "GSE253439"
    wa = base / "GSE278766"
    rows = [
        (f"Slide{i}A", cal / f"GSE325587_Run5830_Slide{i}A_tx_file.csv.gz")
        for i in range(1, 5)
    ]
    rows.extend([
        ("Biopsy_1-3", ed / "GSM8020736_Biopsy_1-3_tx_file.csv.gz"),
        ("Biopsy_4-6", ed / "GSM8020737_Biopsy_4-6_tx_file.csv.gz"),
        ("Biopsy_7-9", ed / "GSM8020738_Biopsy_7-9_tx_file.csv.gz"),
        ("Nephrectomy1-4", ed / "GSM8020739_Nephrectomy1-4_tx_file.csv.gz"),
        ("MTB1", wa / "GSM8554642_KidneymultitissueblockAkileshReprodMTB1_tx_file.csv.gz"),
    ])
    return rows


def control_class(name):
    if re.fullmatch(r"NegPrb\d+", name) or re.fullmatch(r"Negative\d+", name):
        return "negative_probe"
    if name.startswith(("SystemControl", "FalseCode")):
        return "negative_codeword"
    return "biological_or_other"


def count_package(package, path, output, chunk_size):
    output.mkdir(parents=True, exist_ok=True)
    checkpoint = output / f"{package}_counts.csv"
    metadata = output / f"{package}_metadata.json"
    if checkpoint.exists() and metadata.exists():
        record = json.loads(metadata.read_text())
        if record.get("input_bytes") == path.stat().st_size:
            print("REUSED_VERIFIED_SIZE", package, flush=True)
            return record
    started = time.monotonic()
    counts = Counter()
    with path.open("rb") as raw:
        hashed = HashedStream(raw)
        with gzip.GzipFile(fileobj=hashed, mode="rb") as unpacked:
            for chunk in pd.read_csv(
                unpacked, usecols=["target"], dtype={"target": "string"},
                chunksize=chunk_size,
            ):
                if chunk.target.isna().any():
                    raise ValueError(f"Missing target labels: {package}")
                counts.update(chunk.target.value_counts().to_dict())
        source_sha = hashed.sha.hexdigest()
    expr_path = Path(str(path).replace("_tx_file.csv.gz", "_exprMat_file.csv.gz"))
    if package == "Nephrectomy1-4" and not expr_path.exists():
        expr_path = path.parent / "GSM8020739_Nephrectomy_1-4_exprMat_file.csv.gz"
    features = pd.read_csv(expr_path, nrows=0).columns.tolist()
    declared_controls = [f for f in features if control_class(f) != "biological_or_other"]
    known_controls = set(declared_controls) | {k for k in counts if control_class(k) != "biological_or_other"}
    records = []
    for target in sorted(set(counts) | known_controls):
        records.append({
            "pkg": package, "target": target, "total_n": counts[target],
            "control_class": control_class(target),
            "in_expression_matrix_header": target in declared_controls,
            "observed_in_transcripts": target in counts,
        })
    pd.DataFrame(records).to_csv(checkpoint, index=False)
    result = {
        "pkg": package, "input_file": path.name, "input_bytes": path.stat().st_size,
        "input_sha256": source_sha, "transcripts": sum(counts.values()),
        "observed_targets": len(counts), "expression_header_controls": len(declared_controls),
        "control_member_source": "union_of_expression_header_and_observed_transcript_names",
        "seconds": time.monotonic() - started,
    }
    metadata.write_text(json.dumps(result, indent=2))
    print(json.dumps(result), flush=True)
    return result


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--package")
    ap.add_argument("--chunk-size", type=int, default=500000)
    args = ap.parse_args(argv)
    output = Path(args.output)
    for package, path in definitions():
        if args.package and package != args.package:
            continue
        count_package(package, path, output, args.chunk_size)


if __name__ == "__main__":
    main()
