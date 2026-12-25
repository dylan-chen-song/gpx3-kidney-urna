"""Chunked reproduction and repair of the recovered Xenium implementation.

Legacy: all decoded features in background; control probes identified by prefix.
Corrected: feature_type == Gene Expression only in biological background/ranking.
Patient allocation deliberately reproduces the unvalidated historical nearest-neighbor
mapping; this program reports its diagnostics rather than calling it ground truth.
"""
import argparse
import gc
import gzip
import hashlib
import json
from pathlib import Path
import resource
import shutil
import time

import h5py
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree


def unpack(path):
    dest = Path(str(path)[:-3])
    if not dest.exists():
        partial = dest.with_suffix(dest.suffix + ".partial")
        with gzip.open(path, "rb") as src, partial.open("wb") as out:
            shutil.copyfileobj(src, out)
        partial.replace(dest)
    return dest


def panel(path):
    with h5py.File(path, "r") as hf:
        group = hf["matrix/features"]
        return pd.DataFrame({
            k: [v.decode() if isinstance(v, bytes) else str(v) for v in group[k][()]]
            for k in ["id", "name", "feature_type"]
        })


def merge_parts(parts, keys):
    return pd.concat(parts, ignore_index=True).groupby(keys, sort=False, observed=True).sum().reset_index()


def patient_effects(aggregate, version, patient_names, diseases, gsm, slide, radius):
    total = "all_n" if version == "legacy_all_features" else "bio_n"
    outside = "all_o" if version == "legacy_all_features" else "bio_o"
    data = aggregate.copy()
    data["bg_n"] = data[total] - data.g_n
    data["bg_o"] = data[outside] - data.g_o
    data = data[(data.g_n > 0) & (data.bg_n > 0)].copy()
    data["expected_outside_n"] = data.g_n * data.bg_o / data.bg_n
    result = data.groupby("p", observed=True).agg(
        GPX3_total=("g_n", "sum"), GPX3_out=("g_o", "sum"),
        expected_outside_n=("expected_outside_n", "sum"), effective_blocks=("b", "size"),
    ).reset_index()
    result["excess_pp"] = 100 * (result.GPX3_out - result.expected_outside_n) / result.GPX3_total
    result["patient"] = [patient_names[i] for i in result.p]
    result["disease"] = result.patient.map(diseases)
    result["gsm"], result["slide"], result["radius_um"], result["background_version"] = gsm, slide, radius, version
    return result.drop(columns="p")


def process_slide(gzip_path, author, args):
    started = time.monotonic()
    raw, out, cache = Path(args.raw), Path(args.output), Path(args.cache)
    gsm, slide = gzip_path.name.split("_")[:2]
    marker = cache / f"{gsm}_complete.json"
    code_sha = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    if marker.exists() and json.loads(marker.read_text()).get("code_sha256") == code_sha:
        print("REUSE_COMPLETE_SLIDE", gsm, flush=True)
        return json.loads(marker.read_text())
    features = panel(raw / f"{gsm}_{slide}_cell_feature_matrix.h5")
    assert features.name.is_unique
    names = pd.Index(features.name)
    is_bio = features.feature_type.eq("Gene Expression").to_numpy()
    n_features = len(features)
    gene_code = names.get_loc("GPX3")
    features["gsm"], features["slide"] = gsm, slide

    cells = pq.read_table(unpack(raw / f"{gsm}_{slide}_cells.parquet.gz")).to_pandas()
    assert cells.cell_id.is_unique
    cxy = cells[["x_centroid", "y_centroid"]].to_numpy()
    if not np.isfinite(cxy).all():
        raise ValueError(f"Invalid raw cell coordinates: {gsm}")
    cell_tree = cKDTree(cxy)
    cell_index = pd.Index(cells.cell_id.astype(str))
    pat_names = list(author.Patient_Sample_ID.cat.categories)
    biopsy_major = author.groupby("Biopsy_ID", observed=True).Disease.agg(lambda s: s.value_counts().idxmax())
    diseases = pd.DataFrame({
        "patient": author.Patient_Sample_ID,
        "disease_legacy": author.Biopsy_ID.map(biopsy_major).astype(str),
    }).groupby("patient", observed=True).disease_legacy.agg(lambda s: s.value_counts().idxmax()).to_dict()
    author_slide = author[author.Slide_ID.astype(str).eq(slide)]
    mapping_record = {"gsm": gsm, "slide": slide, "raw_cells": len(cells), "author_cells": len(author_slide)}
    if len(author_slide):
        axy = author_slide[["x", "y"]].to_numpy()
        a_tree = cKDTree(axy)
        distance, index = a_tree.query(cxy, workers=1)
        pcode = author_slide.Patient_Sample_ID.cat.codes.to_numpy()[index]
        _, reverse = cell_tree.query(axy, workers=1)
        mapping_record.update({
            "raw_id_exact_author_id_matches": int(cell_index.isin(author_slide.author_id).sum()),
            "mutual_nearest_fraction": float((reverse[index] == np.arange(len(cells))).mean()),
            "raw_to_author_over_5um_fraction": float((distance > 5).mean()),
            "raw_to_author_over_25um_fraction": float((distance > 25).mean()),
            **{f"raw_to_author_distance_q{q}": float(np.percentile(distance, q)) for q in [0, 50, 90, 95, 99, 100]},
            "mapping_validation": "unvalidated_nearest_author_cell_not_identity_ground_truth",
        })
    else:
        pcode = None
        mapping_record["mapping_validation"] = "not_in_author_object_no_patient_assignment"
    pd.DataFrame([mapping_record]).to_csv(out / f"{gsm}_cell_mapping_diagnostics.csv", index=False)

    pf = pq.ParquetFile(unpack(gzip_path))
    raw_counts = np.zeros(n_features, np.int64)
    qv_counts, qv_outside = raw_counts.copy(), raw_counts.copy()
    agg_parts, patient_parts = [], {r: [] for r in [10, 25, 50]}
    coverage = {r: np.zeros((len(pat_names), 4), np.int64) for r in [10, 25, 50]}
    unassigned_distances = []
    unknown_assigned = 0
    total_qv = 0
    for batch in pf.iter_batches(batch_size=args.batch_size, columns=[
        "feature_name", "cell_id", "x_location", "y_location", "qv"
    ]):
        data = batch.to_pandas()
        if data.isna().any().any():
            raise ValueError(f"Missing required transcript fields: {gsm}")
        g_all = names.get_indexer(data.feature_name)
        if (g_all < 0).any():
            raise ValueError(f"Transcript features outside declared panel: {gsm}")
        raw_counts += np.bincount(g_all, minlength=n_features)
        data = data[data.qv >= 20]
        if data.empty:
            continue
        g = names.get_indexer(data.feature_name)
        outside = data.cell_id.eq("UNASSIGNED").to_numpy()
        x, y = data.x_location.to_numpy(), data.y_location.to_numpy()
        if not (np.isfinite(x).all() and np.isfinite(y).all()) or (x < 0).any() or (y < 0).any():
            raise ValueError(f"Coordinate domain incompatible with historical block encoding: {gsm}")
        b = (np.floor(x / 64).astype(np.int64) << 32) | np.floor(y / 64).astype(np.int64)
        total_qv += len(data)
        qv_counts += np.bincount(g, minlength=n_features)
        qv_outside += np.bincount(g[outside], minlength=n_features)
        block_frame = pd.DataFrame({"b": b, "g": g, "o": outside.astype(np.int64)})
        agg_parts.append(block_frame.groupby(["b", "g"], sort=False).agg(
            total_n=("o", "size"), outside_n=("o", "sum")
        ).reset_index())
        if pcode is not None:
            assigned_index = cell_index.get_indexer(data.cell_id)
            valid_assigned = (~outside) & (assigned_index >= 0)
            unknown_assigned += int(((~outside) & (assigned_index < 0)).sum())
            assigned_pat = np.full(len(data), -1, dtype=np.int32)
            assigned_pat[valid_assigned] = pcode[assigned_index[valid_assigned]]
            if outside.any():
                dist, near = cell_tree.query(np.column_stack([x[outside], y[outside]]), workers=1)
                unassigned_distances.append(dist)
            for radius in [10, 25, 50]:
                p = assigned_pat.copy()
                if outside.any():
                    selected = np.flatnonzero(outside)[dist <= radius]
                    p[selected] = pcode[near[dist <= radius]]
                keep = p >= 0
                is_g = g == gene_code
                for j, mask in enumerate([keep, keep & outside, keep & is_g, keep & is_g & outside]):
                    coverage[radius][:, j] += np.bincount(p[mask], minlength=len(pat_names))
                k = np.flatnonzero(keep)
                frame = pd.DataFrame({
                    "p": p[k], "b": b[k], "all_n": np.ones(len(k), np.int64),
                    "all_o": outside[k].astype(np.int64),
                    "bio_n": is_bio[g[k]].astype(np.int64),
                    "bio_o": (is_bio[g[k]] & outside[k]).astype(np.int64),
                    "g_n": is_g[k].astype(np.int64),
                    "g_o": (is_g[k] & outside[k]).astype(np.int64),
                })
                patient_parts[radius].append(frame.groupby(["p", "b"], sort=False).sum().reset_index())
        del data, block_frame

    agg = merge_parts(agg_parts, ["b", "g"])
    del agg_parts
    agg["is_bio"] = is_bio[agg.g]
    agg["bio_n"] = agg.total_n * agg.is_bio
    agg["bio_o"] = agg.outside_n * agg.is_bio
    block_sums = agg.groupby("b")[["total_n", "outside_n", "bio_n", "bio_o"]].sum()
    joined = agg.join(block_sums, on="b", rsuffix="_block")
    gene_results = []
    for version in ["legacy_all_features", "biological_only"]:
        frame = joined if version == "legacy_all_features" else joined[joined.is_bio]
        frame = frame.copy()
        frame["bg_n"] = frame["total_n_block" if version == "legacy_all_features" else "bio_n_block"] - frame.total_n
        frame["bg_o"] = frame["outside_n_block" if version == "legacy_all_features" else "bio_o_block"] - frame.outside_n
        frame = frame[frame.bg_n > 0].copy()
        frame["expected_n"] = frame.total_n * frame.bg_o / frame.bg_n
        gene = frame.groupby("g").agg(
            total_n=("total_n", "sum"), outside_n=("outside_n", "sum"),
            expected_n=("expected_n", "sum"), effective_blocks=("b", "size"),
        ).reset_index()
        gene["excess_pp"] = 100 * (gene.outside_n - gene.expected_n) / gene.total_n
        gene["target"] = names.to_numpy()[gene.g]
        gene["feature_type"] = features.feature_type.to_numpy()[gene.g]
        gene["gsm"], gene["slide"], gene["background_version"] = gsm, slide, version
        gene_results.append(gene)
    pd.concat(gene_results, ignore_index=True).to_csv(out / f"{gsm}_gene_effects.csv", index=False)
    features["raw_total_n"], features["qv20_total_n"], features["qv20_outside_n"] = raw_counts, qv_counts, qv_outside
    features.to_csv(out / f"{gsm}_feature_universe_counts.csv", index=False)
    local_agg = Path(args.local_cache) / f"{gsm}_block_gene_counts.parquet"
    local_agg.parent.mkdir(parents=True, exist_ok=True)
    agg[["b", "g", "total_n", "outside_n"]].to_parquet(local_agg, index=False)
    shutil.copyfile(local_agg, cache / local_agg.name)
    patient_results, coverage_results = [], []
    if pcode is not None:
        for radius in [10, 25, 50]:
            grouped = merge_parts(patient_parts[radius], ["p", "b"])
            for version in ["legacy_all_features", "biological_only"]:
                patient_results.append(patient_effects(grouped, version, pat_names, diseases, gsm, slide, radius))
            cov = pd.DataFrame(coverage[radius], columns=[
                "allocated_qv20_all", "allocated_qv20_outside", "allocated_GPX3", "allocated_GPX3_outside"
            ])
            cov["patient"], cov["gsm"], cov["slide"], cov["radius_um"] = pat_names, gsm, slide, radius
            cov["slide_qv20_all"] = total_qv
            cov["slide_qv20_GPX3"] = int(qv_counts[gene_code])
            coverage_results.append(cov[cov.allocated_qv20_all > 0])
        pd.concat(patient_results, ignore_index=True).to_csv(out / f"{gsm}_patient_effects.csv", index=False)
        pd.concat(coverage_results, ignore_index=True).to_csv(out / f"{gsm}_patient_coverage.csv", index=False)
        ds = np.concatenate(unassigned_distances) if unassigned_distances else np.array([])
        mapping_record.update({
            "assigned_transcripts_missing_raw_cell_id": unknown_assigned,
            **({f"outside_to_raw_distance_q{q}": float(np.percentile(ds, q)) for q in [50, 90, 95, 99, 100]} if len(ds) else {}),
        })
        pd.DataFrame([mapping_record]).to_csv(out / f"{gsm}_cell_mapping_diagnostics.csv", index=False)
    area, nucleus = cells.cell_area.to_numpy(), cells.nucleus_area.to_numpy()
    seg = {
        "gsm": gsm, "slide": slide, "n_cells": len(cells),
        "frac_cell_gt_nuc": float((area > nucleus * 1.05).mean()),
        "median_cell_over_nuc": float(np.median(area / nucleus)),
        "frac_assigned": float(1 - qv_outside.sum() / total_qv),
        "nonpositive_nucleus_area_cells": int((nucleus <= 0).sum()),
        "raw_transcripts": pf.metadata.num_rows, "qv20_transcripts": total_qv,
    }
    pd.DataFrame([seg]).to_csv(out / f"{gsm}_segmentation.csv", index=False)
    record = {
        "gsm": gsm, "slide": slide, "code_sha256": code_sha,
        "seconds": time.monotonic() - started, "raw_transcripts": pf.metadata.num_rows,
        "qv20_transcripts": total_qv,
        "peak_RSS_MiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
    }
    marker.write_text(json.dumps(record, indent=2))
    print(json.dumps(record), flush=True)
    gc.collect()
    return record


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--author", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--cache", required=True)
    ap.add_argument("--local-cache", required=True)
    ap.add_argument("--gsm")
    ap.add_argument("--batch-size", type=int, default=500000)
    args = ap.parse_args(argv)
    for location in [args.output, args.cache, args.local_cache]:
        Path(location).mkdir(parents=True, exist_ok=True)
    author = pd.read_parquet(args.author)
    for path in sorted(Path(args.raw).glob("*_transcripts.parquet.gz")):
        if args.gsm and not path.name.startswith(args.gsm + "_"):
            continue
        process_slide(path, author, args)


if __name__ == "__main__":
    main()
