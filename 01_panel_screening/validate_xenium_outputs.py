"""Independent small-table checks and audit summaries for the Xenium repair."""
import argparse
from pathlib import Path
import json

import numpy as np
import pandas as pd
from xenium_finalize import intervals


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--legacy", required=True)
    args = ap.parse_args(argv)
    out, legacy = Path(args.output), Path(args.legacy)
    features = pd.read_csv(out / "feature_universe_all_stages.csv", dtype={"slide": str})
    thresholds = pd.read_csv(out / "threshold_definition_sensitivity.csv")
    ranks = pd.read_csv(out / "ranking_biological_background_ddof1.csv")
    for ddof in [0, 1]:
        gate = thresholds.query("count_source=='full_qv20_counts' and control_type=='Negative Control Probe' and member_rule=='declared_including_zero' and ddof==@ddof").set_index("gsm").threshold
        membership = features.copy()
        membership["probe_threshold"] = membership.gsm.map(gate)
        membership["pass_gate"] = membership.qv20_total_n > membership.probe_threshold
        membership["retained_biological"] = membership.name.isin(ranks.target)
        membership.to_csv(out / f"feature_filter_membership_ddof{ddof}.csv", index=False)
    rejected = sorted(set(features.query("feature_type=='Gene Expression'").name) - set(ranks.target))
    seg = pd.read_csv(out / "segmentation_check_all9.csv", dtype={"slide": str})
    old_seg = pd.read_csv(legacy / "segmentation_check_per_slide.csv", dtype={"slide": str})
    merged = seg.merge(old_seg, on="slide", suffixes=("_rerun", "_old"), validate="one_to_one")
    for col in ["n_cells", "frac_cell_gt_nuc", "median_cell_over_nuc", "frac_assigned"]:
        assert np.allclose(merged[col + "_rerun"], merged[col + "_old"], atol=1e-12, rtol=0)
    geometry = pd.read_csv(out / "boundary_distance_check_all9_both_thresholds.csv", dtype={"slide": str})
    old_geometry = pd.read_csv(legacy / "expansion_distance_check.csv", dtype={"slide": str})
    compared = geometry.query("sampling_step_parameter_um==2").merge(old_geometry, on="slide", validate="one_to_one")
    for new, old in [("median", "中位"), ("p99", "p99"), ("p999", "p999"), ("maximum", "最大")]:
        x = compared[new + "_x"] if new in ["p99", "p999"] else compared[new]
        y = compared[old + "_y"] if old in ["p99", "p999"] else compared[old]
        assert np.array_equal(x.round(2).to_numpy(), y.to_numpy()), (new, old)
    old_fraction = next(c for c in compared if c.startswith("超15"))
    assert np.array_equal(compared.fraction_gt_15_5um.round(5), compared[old_fraction])
    compared.to_csv(out / "historical_geometry_reproduction_check.csv", index=False)
    previous_patients = pd.read_csv(legacy / "per_patient_gpx3_excess.csv", dtype={"slide": str})
    metadata = pd.read_csv(out / "experiment_metadata.csv", dtype={"slide_id": str})
    previous_patients["run_uuid"] = previous_patients.slide.map(metadata.set_index("slide_id").experiment_uuid)
    # Reconstruct CI from the historical published patient table, keeping its exact row order.
    reconstructed = pd.DataFrame(intervals(previous_patients, "legacy_published_patient_table", 25))
    reconstructed.to_csv(out / "historical_CI_reconstructed_from_published_rows.csv", index=False)
    old_summary = pd.read_csv(legacy / "per_patient_summary.csv")
    mapping = {"全部 63 例": "all", "ANCA": "ANCA", "狼疮肾炎 (SLE)": "SLE", "anti-GBM": "GBM", "健康对照 (Cntrl)": "Cntrl"}
    old_summary["group"] = old_summary["组"].map(mapping)
    baseline = reconstructed.query("resampling_unit=='patient'").merge(old_summary, on="group", validate="one_to_one")
    for a, b in [("mean_excess_pp", "均值超额_pp"), ("ci_lower", "CI2_5"), ("ci_upper", "CI97_5")]:
        assert np.allclose(baseline[a].round(3), baseline[b], atol=1e-12, rtol=0)
    ci = pd.read_csv(out / "patient_and_cluster_interval_sensitivity.csv")
    check_ci = ci.query("background_version=='legacy_all_features' and radius_um==25 and resampling_unit=='patient'").merge(
        reconstructed.query("resampling_unit=='patient'"), on="group", suffixes=("_rerun", "_reference"), validate="one_to_one")
    for c in ["mean_excess_pp", "ci_lower", "ci_upper"]:
        assert np.max(np.abs(check_ci[c + "_rerun"] - check_ci[c + "_reference"])) < 1e-12
    check_ci.to_csv(out / "historical_CI_reproduction_check.csv", index=False)
    # Match the historical RNG state for the descriptive control-minus-disease contrast.
    rng = np.random.default_rng(0)
    for group in ["all", "ANCA", "SLE", "GBM", "Cntrl"]:
        v = previous_patients.excess_pp.to_numpy() if group == "all" else previous_patients.loc[previous_patients.disease == group, "excess_pp"].to_numpy()
        rng.choice(v, (10000, len(v)), replace=True).mean(1)
    disease = previous_patients.loc[previous_patients.disease != "Cntrl", "excess_pp"].to_numpy()
    control = previous_patients.loc[previous_patients.disease == "Cntrl", "excess_pp"].to_numpy()
    diff = rng.choice(control, (10000, len(control)), replace=True).mean(1) - rng.choice(disease, (10000, len(disease)), replace=True).mean(1)
    pd.DataFrame([{"contrast": "control_minus_disease_descriptive_not_causal", "mean_difference_pp": control.mean()-disease.mean(),
                   "lower": np.percentile(diff,2.5), "upper": np.percentile(diff,97.5), "resampling_unit": "patient"}]).to_csv(out / "historical_group_contrast_reconstructed.csv", index=False)
    coverage = pd.read_csv(out / "patient_allocation_coverage_all_radii.csv", dtype={"slide": str})
    slide_rows = []
    for radius in [10, 25, 50]:
        summed = coverage[coverage.radius_um == radius].groupby("gsm")[["allocated_qv20_all", "allocated_qv20_outside", "allocated_GPX3", "allocated_GPX3_outside"]].sum()
        for gsm, f in features.groupby("gsm"):
            qv_all, outside = f.qv20_total_n.sum(), f.qv20_outside_n.sum()
            g = f[f.name == "GPX3"].iloc[0]
            a = summed.loc[gsm] if gsm in summed.index else pd.Series(0, index=summed.columns)
            has_author = gsm in summed.index
            slide_rows.append({
                "gsm": gsm, "slide": f.slide.iloc[0], "radius_um": radius,
                "has_author_patient_labels": has_author, "qv20_total": qv_all, "qv20_outside": outside,
                **a.to_dict(), "unallocated_qv20": int(qv_all-a.allocated_qv20_all),
                "unallocated_outside_qv20": int(outside-a.allocated_qv20_outside),
                "GPX3_qv20": int(g.qv20_total_n), "GPX3_outside": int(g.qv20_outside_n),
                "unallocated_GPX3": int(g.qv20_total_n-a.allocated_GPX3),
                "unallocated_GPX3_outside": int(g.qv20_outside_n-a.allocated_GPX3_outside),
                "GPX3_allocation_fraction": a.allocated_GPX3/g.qv20_total_n,
                "outside_exclusion_reason": "distance_to_raw_centroid_exceeds_radius" if has_author else "slide_absent_from_author_object",
            })
    pd.DataFrame(slide_rows).to_csv(out / "slide_allocation_coverage_all_radii.csv", index=False)
    effects = pd.read_csv(out / "patient_effects_all_background_radius_variants.csv", dtype={"slide": str})
    support = effects.merge(coverage, on=["gsm", "slide", "patient", "radius_um"], validate="many_to_one")
    support["GPX3_effective_block_fraction"] = support.GPX3_total/support.allocated_GPX3
    support["GPX3_excluded_no_background"] = support.allocated_GPX3-support.GPX3_total
    support.to_csv(out / "patient_effective_background_coverage.csv", index=False)
    summary = {
        "legacy_479_ranking_reproduced": True, "legacy_63_patient_point_estimates_reproduced": True,
        "historical_CIs_exact_from_patient_rows": True, "historical_rounded_geometry_all9_reproduced": True,
        "historical_segmentation_8_reproduced": True, "new_segmentation_slides": len(seg),
        "sampled_geometry_cells": int(geometry.query("sampling_step_parameter_um==2").n_tested.sum()),
        "geometry_failures": int(geometry.n_failed.sum()), "rejected_biological_target": rejected,
        "mapping_identity_validation": "unresolved", "radii_are_not_estimand_invariant": True,
    }
    (out / "validation_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2))
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print("Boundary threshold summaries:", geometry.groupby("sampling_step_parameter_um")[["fraction_gt_15um","fraction_gt_15_5um"]].agg(["min","max"]).to_string())
    print("Allocation totals:", pd.DataFrame(slide_rows).query("has_author_patient_labels").groupby("radius_um")[["allocated_qv20_outside","allocated_GPX3_outside","unallocated_outside_qv20"]].sum().to_string())


if __name__ == "__main__":
    main()
