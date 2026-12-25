"""Audit author metadata and historical nearest-neighbor allocation, without fitting X."""
import argparse
from pathlib import Path
import gzip
import json

import h5py
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree
from xenium_repair import unpack


def read_author(h5ad):
    with h5py.File(h5ad, "r") as h:
        obs = h["obs"]
        data = {}
        for key in ["Patient_Sample_ID", "Slide_ID", "Slide_num", "Biopsy_ID", "Disease"]:
            node = obs[key]
            categories = node["categories"].asstr()[()]
            data[key] = pd.Categorical.from_codes(node["codes"][()], categories)
        xy = h["obsm/spatial"][()]
        for i, key in enumerate(["x", "y"]):
            assert np.array_equal(obs[key][()], xy[:, i]), f"obs {key} and spatial disagree"
            data[key] = xy[:, i]
        data["author_id"] = obs[obs.attrs["_index"]].asstr()[()]
    result = pd.DataFrame(data)
    assert result.author_id.is_unique and not result.isna().any().any()
    return result


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--raw", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--author-output", required=True, help="Local parquet path")
    args = ap.parse_args(argv)
    out = Path(args.output)
    author = read_author(args.h5ad)
    local = Path(args.author_output)
    local.parent.mkdir(parents=True, exist_ok=True)
    author.to_parquet(local, index=False)
    experiments = []
    for path in sorted(Path(args.raw).glob("*_experiment.xenium.gz")):
        with gzip.open(path, "rt") as stream:
            record = json.load(stream)
        experiments.append({"filename": path.name, **{k: v for k, v in record.items() if not isinstance(v, dict)}})
    metadata = pd.DataFrame(experiments)
    assert metadata.slide_id.nunique() == 9
    metadata.to_csv(out / "experiment_metadata.csv", index=False)
    relations = author.groupby(
        ["Patient_Sample_ID", "Slide_ID", "Biopsy_ID", "Disease"], observed=True
    ).size().rename("author_cells").reset_index()
    relations["run_uuid"] = relations.Slide_ID.astype(str).map(metadata.set_index("slide_id").experiment_uuid)
    relations.to_csv(out / "author_patient_biopsy_slide_disease_relations.csv", index=False)
    hierarchy = relations.groupby("Patient_Sample_ID", observed=True).agg(
        n_slides=("Slide_ID", "nunique"), n_biopsy_ids=("Biopsy_ID", "nunique"),
        n_runs=("run_uuid", "nunique"), n_disease_labels=("Disease", "nunique"),
        n_author_cells=("author_cells", "sum"),
    ).reset_index()
    hierarchy.to_csv(out / "patient_observed_hierarchy.csv", index=False)
    biopsy_major = author.groupby("Biopsy_ID", observed=True).Disease.agg(lambda s: s.value_counts().idxmax())
    author["derived_biopsy_majority_disease"] = author.Biopsy_ID.map(biopsy_major).astype(str)
    labels = author.groupby(
        ["Patient_Sample_ID", "Disease", "derived_biopsy_majority_disease"], observed=True
    ).size().rename("author_cells").reset_index()
    labels.to_csv(out / "original_vs_derived_disease_labels.csv", index=False)
    shared = author.groupby("Biopsy_ID", observed=True).agg(
        n_patients=("Patient_Sample_ID", "nunique"),
        patients=("Patient_Sample_ID", lambda s: "|".join(sorted(s.unique()))),
        n_original_diseases=("Disease", "nunique"),
        original_diseases=("Disease", lambda s: "|".join(sorted(s.unique()))),
        n_slides=("Slide_ID", "nunique"), author_cells=("author_id", "size"),
    ).reset_index()
    shared.to_csv(out / "biopsy_ID_reuse_and_hierarchy.csv", index=False)
    all_rows = []
    for path in sorted(Path(args.raw).glob("*_cells.parquet.gz")):
        gsm, slide = path.name.split("_")[:2]
        a = author[author.Slide_ID.astype(str) == slide]
        if a.empty:
            continue
        cells = pq.read_table(unpack(path), columns=["cell_id", "x_centroid", "y_centroid"]).to_pandas()
        xy = cells[["x_centroid", "y_centroid"]].to_numpy()
        axy = a[["x", "y"]].to_numpy()
        distances, nearest = cKDTree(axy).query(xy, k=2, workers=1)
        _, reverse = cKDTree(xy).query(axy, workers=1)
        pats = a.Patient_Sample_ID.astype(str).to_numpy()
        mapped = pats[nearest[:, 0]]
        diagnostic = pd.DataFrame({
            "patient": mapped, "distance": distances[:, 0],
            "nearest_two_author_cells_different_patient": pats[nearest[:, 0]] != pats[nearest[:, 1]],
            "nearest_two_distance_gap_um": distances[:, 1] - distances[:, 0],
            "mutual_nearest": reverse[nearest[:, 0]] == np.arange(len(cells)),
        })
        for patient, sub in diagnostic.groupby("patient"):
            all_rows.append({
                "gsm": gsm, "slide": slide, "patient": patient, "mapped_raw_cells": len(sub),
                "median_raw_to_author_um": sub.distance.median(),
                "p99_raw_to_author_um": sub.distance.quantile(0.99),
                "max_raw_to_author_um": sub.distance.max(),
                "raw_to_author_gt25um_cells": int((sub.distance > 25).sum()),
                "mutual_nearest_fraction": sub.mutual_nearest.mean(),
                "nearest_two_author_cells_different_patient_n": int(sub.nearest_two_author_cells_different_patient.sum()),
                "median_nearest_two_distance_gap_um": sub.nearest_two_distance_gap_um.median(),
                "validation": "internal_diagnostic_not_true_misassignment_rate",
            })
    pd.DataFrame(all_rows).to_csv(out / "raw_to_author_mapping_by_patient.csv", index=False)
    print("Author cells:", len(author), "patient IDs:", author.Patient_Sample_ID.nunique())
    print("Shared biopsy IDs:", int((shared.n_patients > 1).sum()))
    print("Original within-patient disease conflicts:", int((author.groupby("Patient_Sample_ID", observed=True).Disease.nunique() > 1).sum()))
    print("X13 label provenance:", labels[labels.Patient_Sample_ID.astype(str).str.startswith("X13")].to_dict("records"))
    print("Raw cells with nearest two authors from different patients:", sum(r["nearest_two_author_cells_different_patient_n"] for r in all_rows))


if __name__ == "__main__":
    main()
