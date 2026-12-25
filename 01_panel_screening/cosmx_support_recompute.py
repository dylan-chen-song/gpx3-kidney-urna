"""Reconstruct 64-um sufficient statistics using frozen masks and polygon offsets.

This is a new streaming reconstruction, not a recovered historical script.
Outside lookup is mask==0, exactly equivalent to signed EDT >0 for binary masks.
The polygon offset/dimension estimates are reused, not re-fit. No bootstrap here.
"""
import argparse
from collections import OrderedDict
import gc
import hashlib
import json
from pathlib import Path
import resource
import tarfile
import time

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw
import tifffile

PX_UM = 0.120280945
NEG = ("NegPrb", "Negative", "SystemControl", "Blank")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--local-cache", required=True)
    ap.add_argument("--cache", required=True)
    ap.add_argument("--pkg")
    args = ap.parse_args(argv)
    out, local, cache = map(Path, [args.output, args.local_cache, args.cache])
    local.mkdir(parents=True, exist_ok=True)
    cache.mkdir(parents=True, exist_ok=True)
    ce = pd.read_csv(out / "gene_package_input_versions.csv").query("version=='corrected'")
    raw_counts = pd.read_csv(out / "raw_target_counts_all9.csv")
    code_sha = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    jobs = []
    cal = Path("data/GSE325587")
    for i in range(1, 5):
        jobs.append((f"Slide{i}A", cal / f"GSE325587_Run5830_Slide{i}A_tx_file.csv.gz", None))
    for path in sorted(Path("data/GSE253439").glob("*_tx_file.csv.gz")):
        jobs.append((path.name.split("_", 1)[1].split("_tx_file")[0], path, path.name.split("_tx_file")[0]))
    root = Path("data/GSE278766")
    washington = next(root.glob("*_tx_file.csv.gz"))
    jobs.append(("MTB1", washington, washington.name.split("_tx_file")[0]))
    for pkg, tx, stem in jobs:
        if args.pkg and args.pkg != pkg:
            continue
        saved = cache / f"{pkg}_support.csv"
        marker = cache / f"{pkg}_complete.json"
        if saved.exists() and marker.exists() and json.loads(marker.read_text()).get("code_sha256") == code_sha:
            print("REUSE_SUPPORT", pkg, flush=True)
            continue
        started = time.monotonic()
        labels = local / pkg
        polygons, offsets, dims = None, None, None
        if stem is None:
            labels.mkdir(exist_ok=True)
            archive = cal / f"GSE325587_CellLabels_slide{pkg[5:]}.tar.gz"
            with tarfile.open(archive, "r:gz") as tf:
                for member in tf:
                    name = Path(member.name).name
                    if member.isfile() and name.startswith("CellLabels_F") and name.endswith(".tif"):
                        dest = labels / name
                        if not dest.exists():
                            with tf.extractfile(member) as src, dest.open("wb") as dst:
                                import shutil
                                shutil.copyfileobj(src, dst)
        else:
            poly_path = next(p for sep in ["_", "-"] if (p := tx.parent / f"{stem}{sep}polygons.csv.gz").exists())
            poly = pd.read_csv(poly_path, usecols=["fov", "cellID", "x_local_px", "y_local_px"],
                               dtype={"fov": "int16", "cellID": "int32", "x_local_px": "float32", "y_local_px": "float32"})
            polygons = {int(f): s for f, s in poly.groupby("fov", sort=False)}
            baseline = Path("results/gpx3_independent_dataset/corrected_rerun")
            offsets = pd.read_csv(baseline / f"per_FOV_offsets_{stem}.csv").set_index("fov")
            dims = pd.read_csv(baseline / f"per_FOV_stats_{stem}.csv").set_index("fov")
            del poly
        masks = OrderedDict()

        def get_mask(f):
            if f in masks:
                masks.move_to_end(f)
                return masks[f]
            if stem is None:
                mask = tifffile.imread(labels / f"CellLabels_F{f:03d}.tif") > 0
            else:
                W, H = int(dims.loc[f, "W"]), int(dims.loc[f, "H"])
                img = Image.new("1", (W, H), 0)
                draw = ImageDraw.Draw(img)
                for _, p in polygons[f].groupby("cellID", sort=False):
                    if len(p) >= 3:
                        draw.polygon(list(zip(p.x_local_px, p.y_local_px)), fill=1)
                mask = np.asarray(img, dtype=bool)
            masks[f] = mask
            if len(masks) > 8:
                masks.popitem(last=False)
            return mask

        names = pd.Index(raw_counts.loc[raw_counts.pkg == pkg, "target"])
        assert names.is_unique
        is_bio = ~np.asarray(names.str.startswith(NEG))
        parts, nrows = [], 0
        all_n, all_o = np.zeros(len(names), dtype=np.int64), np.zeros(len(names), dtype=np.int64)
        for chunk in pd.read_csv(tx, usecols=["fov", "x_local_px", "y_local_px", "target"],
                                 dtype={"fov": "int16", "x_local_px": "float32", "y_local_px": "float32", "target": "category"},
                                 chunksize=1000000):
            nrows += len(chunk)
            for fov, sub in chunk.groupby("fov", observed=True, sort=False):
                f = int(fov)
                mask = get_mask(f)
                xs, ys = sub.x_local_px.to_numpy(), sub.y_local_px.to_numpy()
                if stem is None:
                    col, row = np.floor(xs).astype(np.int32), 4255-np.floor(ys).astype(np.int32)
                else:
                    col = np.floor(xs + int(offsets.loc[f, "dx"])).astype(np.int32)
                    row = np.floor(ys + int(offsets.loc[f, "dy"])).astype(np.int32)
                valid = (col >= 0) & (col < mask.shape[1]) & (row >= 0) & (row < mask.shape[0])
                outside = np.ones(len(sub), dtype=bool)
                outside[valid] = ~mask[row[valid], col[valid]]
                g = names.get_indexer(sub.target.astype(str))
                assert (g >= 0).all()
                all_n += np.bincount(g, minlength=len(names))
                all_o += np.bincount(g[outside], minlength=len(names))
                bio = is_bio[g]
                frame = pd.DataFrame({"fov": f, "bx": np.floor(col[bio]*PX_UM/64).astype(np.int32),
                                      "by": np.floor(row[bio]*PX_UM/64).astype(np.int32), "g": g[bio],
                                      "o": outside[bio].astype(np.int64)})
                parts.append(frame.groupby(["fov", "bx", "by", "g"], sort=False).agg(n=("o", "size"), outside_n=("o", "sum")).reset_index())
        a = pd.concat(parts, ignore_index=True).groupby(["fov", "bx", "by", "g"], sort=False)[["n", "outside_n"]].sum().reset_index()
        totals = a.groupby(["fov", "bx", "by"])[["n", "outside_n"]].transform("sum")
        a["valid_bg"] = totals.n > a.n
        a["expected_n"] = np.where(a.valid_bg, a.n * (totals.outside_n-a.outside_n)/(totals.n-a.n), 0)
        valid_a = a[a.valid_bg]
        s = valid_a.groupby("g").agg(effective_total_n=("n", "sum"), effective_outside_n=("outside_n", "sum"),
                                      expected_outside_n=("expected_n", "sum"), effective_blocks=("n", "size")).reindex(np.flatnonzero(is_bio), fill_value=0)
        s["target"] = names.to_numpy()[s.index]
        s["whole_total_n"], s["whole_outside_n"] = all_n[s.index], all_o[s.index]
        s["expected_fraction"] = s.expected_outside_n/s.effective_total_n
        s["historical_estimand_pp"] = 100*(s.whole_outside_n/s.whole_total_n-s.expected_fraction)
        s["same_support_excess_pp"] = 100*(s.effective_outside_n/s.effective_total_n-s.expected_fraction)
        s["pkg"] = pkg
        comparison = s.merge(ce[ce.pkg == pkg], on=["pkg", "target"], validate="one_to_one")
        delta = (comparison.historical_estimand_pp-comparison.excess_pp).abs().max()
        assert delta < 1e-8, (pkg, "Frozen masks/offsets did not reproduce corrected effects", delta)
        assert (comparison.whole_total_n == comparison.total_n).all()
        assert (comparison.whole_outside_n == comparison.outside_n).all()
        s.reset_index(drop=True).to_csv(saved, index=False)
        record = {"pkg": pkg, "transcripts": nrows, "seconds": time.monotonic()-started,
                  "maximum_effect_difference_pp": delta, "code_sha256": code_sha,
                  "peak_RSS_MiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024}
        marker.write_text(json.dumps(record, indent=2))
        print(json.dumps(record), flush=True)
        del parts, a, polygons, masks
        gc.collect()
    if not args.pkg:
        tables = sorted(cache.glob("*_support.csv"))
        assert len(tables) == 9
        pd.concat([pd.read_csv(p) for p in tables], ignore_index=True).to_csv(out / "whole_vs_effective_support_all_genes.csv", index=False)


if __name__ == "__main__":
    main()
