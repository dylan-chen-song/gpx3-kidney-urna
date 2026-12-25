"""Finalize declared/effective universes, ranking, allocation coverage, and intervals."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def make_ranking(effects, candidates, gate, counts=None):
    data = effects[effects.target.isin(candidates)].copy()
    if counts is not None:
        data = data.merge(counts[["gsm", "name", "qv20_total_n"]], left_on=["gsm", "target"],
                          right_on=["gsm", "name"], validate="one_to_one")
        data["pass_gate"] = data.qv20_total_n > data.gsm.map(gate)
    else:
        data["pass_gate"] = data.total_n > data.gsm.map(gate)
    kept = data.groupby("target").pass_gate.sum().loc[lambda s: s == 9].index
    data = data[data.target.isin(kept)].copy()
    data["within_slide_rank"] = data.groupby("gsm").excess_pp.rank(ascending=False, method="min")
    data["positive"] = (data.excess_pp > 0).astype(int)
    result = data.groupby("target").agg(
        mean_excess_pp=("excess_pp", "mean"), min_excess_pp=("excess_pp", "min"),
        worst_rank=("within_slide_rank", "max"), positive_slides=("positive", "sum"),
        n_slides=("gsm", "nunique"),
    ).reset_index().sort_values("mean_excess_pp", ascending=False).reset_index(drop=True)
    result.insert(0, "rank", np.arange(1, len(result) + 1))
    return result


def intervals(patient, version, radius):
    # Preserve the historical generator's group order and seed for exact replication.
    rng = np.random.default_rng(0)
    results = []
    for group in ["all", "ANCA", "SLE", "GBM", "Cntrl"]:
        sub = patient if group == "all" else patient[patient.disease == group]
        vals = sub.excess_pp.to_numpy()
        if not len(vals):
            continue
        boot = rng.choice(vals, size=(10000, len(vals)), replace=True).mean(axis=1)
        lo, hi = np.percentile(boot, [2.5, 97.5])
        results.append({
            "background_version": version, "radius_um": radius, "group": group,
            "n_patients": len(vals), "positive_patients": int((vals > 0).sum()),
            "mean_excess_pp": vals.mean(), "ci_lower": lo, "ci_upper": hi,
            "resampling_unit": "patient", "interpretation": "conditional_on_observed_mapping_slides_and_runs",
        })
        for unit in ["slide", "run_uuid"]:
            if unit not in sub:
                continue
            clusters = sub.groupby(unit).excess_pp.agg(["sum", "size"])
            if len(clusters) < 2:
                continue
            crng = np.random.default_rng(0)
            draws = crng.integers(0, len(clusters), (10000, len(clusters)))
            means = clusters["sum"].to_numpy()[draws].sum(axis=1) / clusters["size"].to_numpy()[draws].sum(axis=1)
            c_lo, c_hi = np.percentile(means, [2.5, 97.5])
            results.append({
                "background_version": version, "radius_um": radius, "group": group,
                "n_patients": len(vals), "positive_patients": int((vals > 0).sum()),
                "mean_excess_pp": vals.mean(), "ci_lower": c_lo, "ci_upper": c_hi,
                "resampling_unit": unit, "n_clusters": len(clusters),
                "interpretation": "few_cluster_bootstrap_diagnostic_not_validated_population_coverage",
            })
    return results


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--legacy", required=True)
    args = ap.parse_args(argv)
    out, legacy_root = Path(args.output), Path(args.legacy)
    features = pd.concat([pd.read_csv(p, dtype={"slide": str}) for p in sorted(out.glob("GSM*_feature_universe_counts.csv"))], ignore_index=True)
    effects = pd.concat([pd.read_csv(p, dtype={"slide": str}) for p in sorted(out.glob("GSM*_gene_effects.csv"))], ignore_index=True)
    assert features.gsm.nunique() == effects.gsm.nunique() == 9
    for v, short in [("legacy_all_features", "legacy"), ("biological_only", "biological")]:
        keys = set(zip(effects.loc[effects.background_version == v, "gsm"], effects.loc[effects.background_version == v, "target"]))
        features[f"has_effective_block_{short}"] = [(g, n) in keys for g, n in zip(features.gsm, features.name)]
    features.to_csv(out / "feature_universe_all_stages.csv", index=False)
    summary = []
    for (gsm, kind), sub in features.groupby(["gsm", "feature_type"]):
        summary.append({
            "gsm": gsm, "feature_type": kind, "declared": len(sub),
            "raw_present": int((sub.raw_total_n > 0).sum()),
            "qv20_present": int((sub.qv20_total_n > 0).sum()),
            "legacy_effective": int(sub.has_effective_block_legacy.sum()),
            "biological_effective": int(sub.has_effective_block_biological.sum()),
        })
    pd.DataFrame(summary).to_csv(out / "feature_universe_stage_summary.csv", index=False)
    controls = features[features.feature_type != "Gene Expression"].copy()
    controls.to_csv(out / "all_control_counts_by_type.csv", index=False)
    legacy_effect = effects[effects.background_version == "legacy_all_features"]
    biological_effect = effects[effects.background_version == "biological_only"]
    effective_counts = legacy_effect.set_index(["gsm", "target"]).total_n
    threshold_rows = []
    for gsm, sub in controls.groupby("gsm"):
        for source in ["legacy_effective_block_counts", "full_qv20_counts"]:
            work = sub.copy()
            work["count"] = ([effective_counts.get((gsm, n), 0) for n in work.name]
                             if source.startswith("legacy") else work.qv20_total_n)
            for kind in ["Negative Control Probe", "Negative Control Codeword", "all_61_mixed_controls"]:
                group = work if kind == "all_61_mixed_controls" else work[work.feature_type == kind]
                for member_rule in ["observed_only", "declared_including_zero"]:
                    chosen = group[group["count"] > 0] if member_rule == "observed_only" else group
                    for ddof in [0, 1]:
                        values = chosen["count"].to_numpy()
                        threshold_rows.append({
                            "gsm": gsm, "count_source": source, "control_type": kind,
                            "member_rule": member_rule, "ddof": ddof, "n_controls": len(values),
                            "n_zero": int((values == 0).sum()), "mean": values.mean(),
                            "sd": values.std(ddof=ddof), "threshold": values.mean() + 2 * values.std(ddof=ddof),
                        })
    thresholds = pd.DataFrame(threshold_rows)
    thresholds.to_csv(out / "threshold_definition_sensitivity.csv", index=False)
    gate_legacy = thresholds.query(
        "count_source=='legacy_effective_block_counts' and control_type=='Negative Control Probe' and member_rule=='observed_only' and ddof==1"
    ).set_index("gsm").threshold.to_dict()
    common = legacy_effect.groupby("target").gsm.nunique().loc[lambda s: s == 9].index
    # Exact recovered historical exclusion rule; type-safe biological exclusion is separate.
    historical_candidates = [n for n in common if not n.startswith("NegControlProbe")]
    old_rank = make_ranking(legacy_effect, historical_candidates, gate_legacy)
    old_rank.to_csv(out / "ranking_legacy_reproduced.csv", index=False)
    previous = pd.read_csv(legacy_root / "ranking_xenium_9pkg.csv")
    compared = old_rank.merge(previous, on="target", validate="one_to_one")
    assert len(compared) == len(previous) == 479
    assert (compared.mean_excess_pp - compared["平均超额"]).abs().max() < 1e-10
    bio_candidates = features.query("feature_type=='Gene Expression'").groupby("name").gsm.nunique().loc[lambda s: s == 9].index
    final_ranks = {}
    for ddof in [0, 1]:
        gate = thresholds.query(
            "count_source=='full_qv20_counts' and control_type=='Negative Control Probe' and member_rule=='declared_including_zero' and ddof==@ddof"
        ).set_index("gsm").threshold.to_dict()
        result = make_ranking(biological_effect, bio_candidates, gate, features)
        result.to_csv(out / f"ranking_biological_background_ddof{ddof}.csv", index=False)
        final_ranks[ddof] = result
    print("Legacy common effective universe:", len(common))
    print("Common effective members by type:", features[features.name.isin(common)].drop_duplicates("name").feature_type.value_counts().to_dict())
    print("Common declared biological universe:", len(bio_candidates))
    print("GPX3 legacy:", old_rank.query("target=='GPX3'").to_dict("records"))
    print("GPX3 corrected:", final_ranks[1].query("target=='GPX3'").to_dict("records"))

    patient = pd.concat([pd.read_csv(p, dtype={"slide": str}) for p in sorted(out.glob("GSM*_patient_effects.csv"))], ignore_index=True)
    metadata = pd.read_csv(out / "experiment_metadata.csv", dtype={"slide_id": str})
    patient["run_uuid"] = patient.slide.map(metadata.set_index("slide_id").experiment_uuid)
    baseline = patient.query("background_version=='legacy_all_features' and radius_um==25").sort_values(["disease", "patient"])
    previous_patients = pd.read_csv(legacy_root / "per_patient_gpx3_excess.csv")
    cmp = baseline.merge(previous_patients, on="patient", suffixes=("_rerun", "_published"), validate="one_to_one")
    assert len(cmp) == len(previous_patients) == 63
    assert (cmp.GPX3_total_rerun == cmp.GPX3_total_published).all()
    assert (cmp.GPX3_out_rerun == cmp.GPX3_out_published).all()
    assert (cmp.excess_pp_rerun - cmp.excess_pp_published).abs().max() < 1e-10
    patient.to_csv(out / "patient_effects_all_background_radius_variants.csv", index=False)
    summaries, leave_one = [], []
    for (version, radius), sub in patient.groupby(["background_version", "radius_um"]):
        assert sub.patient.is_unique, "Repeated patients require within-patient molecular weighting before bootstrap."
        sub = sub.sort_values(["disease", "patient"])
        summaries.extend(intervals(sub, version, radius))
        for slide in sub.slide.unique():
            remaining = sub[sub.slide != slide]
            leave_one.append({
                "background_version": version, "radius_um": radius, "excluded_slide": slide,
                "patients_remaining": len(remaining), "mean_excess_pp": remaining.excess_pp.mean(),
            })
    pd.DataFrame(summaries).to_csv(out / "patient_and_cluster_interval_sensitivity.csv", index=False)
    pd.DataFrame(leave_one).to_csv(out / "leave_one_slide_out_sensitivity_not_CI.csv", index=False)
    without_x13 = patient[patient.patient != "X13_GBM"]
    extra = []
    for (version, radius), sub in without_x13.groupby(["background_version", "radius_um"]):
        extra.extend(intervals(sub.sort_values(["disease", "patient"]), version, radius))
    pd.DataFrame(extra).to_csv(out / "historical_X13_exclusion_sensitivity.csv", index=False)
    for suffix, name in [("patient_coverage", "patient_allocation_coverage_all_radii"),
                         ("cell_mapping_diagnostics", "cell_mapping_diagnostics_all_slides"),
                         ("segmentation", "segmentation_check_all9")]:
        combined = pd.concat([pd.read_csv(p, dtype={"slide": str}) for p in sorted(out.glob(f"GSM*_{suffix}.csv"))], ignore_index=True)
        combined.to_csv(out / f"{name}.csv", index=False)
    print("Patient reproduction rows:", len(cmp), "maximum pp error:", (cmp.excess_pp_rerun - cmp.excess_pp_published).abs().max())
    print(pd.DataFrame(summaries).query("radius_um==25 and group=='all'").to_string(index=False))


if __name__ == "__main__":
    main()
