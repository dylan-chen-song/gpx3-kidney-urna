"""Use complete raw control counts to finalize the CosMx reconciliation."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from cosmx_reconcile import PUBLISHED_THRESHOLDS, ranking, packages


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--universe", required=True)
    ap.add_argument("--source-root", default="results")
    args = ap.parse_args(argv)
    output, countroot = Path(args.output), Path(args.counts)
    inputs = sorted(countroot.glob("*_counts.csv"))
    if len(inputs) != 9:
        raise ValueError(f"Expected 9 complete count tables, found {len(inputs)}")
    counts = pd.concat([pd.read_csv(path) for path in inputs], ignore_index=True)
    counts.to_csv(output / "raw_target_counts_all9.csv", index=False)
    controls = counts[counts.control_class != "biological_or_other"].copy()
    controls.to_csv(output / "raw_control_counts_all9.csv", index=False)
    metadata = [json.loads(path.read_text()) for path in sorted(countroot.glob("*_metadata.json"))]
    pd.DataFrame(metadata).to_csv(output / "raw_input_checksums_and_counts.csv", index=False)
    rows = []
    for pkg, frame in controls.groupby("pkg"):
        for kind in ["negative_probe", "all_control_classes"]:
            sub = frame if kind == "all_control_classes" else frame[frame.control_class == kind]
            for mode in ["observed_only", "known_panel_including_zero"]:
                sel = sub[sub.observed_in_transcripts] if mode == "observed_only" else sub
                for ddof in [0, 1]:
                    v = sel.total_n.to_numpy()
                    mean, sd = v.mean(), v.std(ddof=ddof)
                    rows.append({
                        "pkg": pkg, "control_set": kind, "member_rule": mode, "ddof": ddof,
                        "n_controls": len(v), "n_zero": int((v == 0).sum()),
                        "negative_total": int(v.sum()), "mean": mean, "sd": sd,
                        "threshold": mean + 2 * sd,
                        "completeness_basis": "expression_matrix_header_union_observed_controls",
                    })
    thresholds = pd.DataFrame(rows)
    thresholds.to_csv(output / "control_threshold_variants.csv", index=False)
    exact = thresholds.query(
        "control_set == 'negative_probe' and member_rule == 'known_panel_including_zero' and ddof == 0"
    ).set_index("pkg").threshold.to_dict()
    effects = pd.read_csv(output / "gene_package_input_versions.csv")
    legacy_core = pd.read_csv(output / "gene_package_core_counts.csv")
    corrected_core = []
    for pkg, lab, base, stem in packages(Path(args.source_root)):
        directory = base / "corrected_rerun" if lab == "Calgary" else base
        corrected_core.append(pd.read_csv(directory / f"per_gene_core_{stem}.csv").assign(pkg=pkg))
    core = pd.concat(corrected_core, ignore_index=True)
    core.to_csv(output / "gene_package_core_counts_corrected.csv", index=False)
    universe = pd.read_csv(args.universe).target.tolist()
    count_check = core.merge(
        counts[["pkg", "target", "total_n"]], on=["pkg", "target"],
        suffixes=("_core", "_raw"), validate="one_to_one",
    )
    count_check["raw_minus_core"] = count_check.total_n_raw - count_check.total_n_core
    count_check.to_csv(output / "raw_vs_corrected_core_target_count_check.csv", index=False)
    if count_check.raw_minus_core.abs().max() != 0:
        raise ValueError("Raw/core counts differ: adjudicate before finalizing.")
    threshold_compare = pd.DataFrame({
        "published_rounded_threshold": pd.Series(PUBLISHED_THRESHOLDS),
        "recounted_exact_ddof0_threshold": pd.Series(exact),
    })
    threshold_compare.index.name = "pkg"
    threshold_compare.to_csv(output / "published_vs_exact_thresholds.csv")
    for ddof in [0, 1]:
        main_gate = thresholds.query(
            "control_set == 'negative_probe' and member_rule == 'known_panel_including_zero' and ddof == @ddof"
        ).set_index("pkg").threshold.to_dict()
        r = ranking(effects.query("version == 'corrected'"), core, universe, main_gate)
        r.to_csv(output / f"ranking_corrected_exact_controls_ddof{ddof}.csv", index=False)
        old = ranking(effects.query("version == 'source_executed'"), legacy_core, universe, PUBLISHED_THRESHOLDS)
        membership = pd.DataFrame({"target": sorted(set(old.target) | set(r.target))})
        membership["in_legacy_276"] = membership.target.isin(old.target)
        membership["in_fully_corrected"] = membership.target.isin(r.target)
        membership.to_csv(output / f"retention_membership_change_ddof{ddof}.csv", index=False)
        gate207 = dict(main_gate)
        gate207["MTB1"] = thresholds.query(
            "pkg == 'MTB1' and control_set == 'all_control_classes' and member_rule == 'known_panel_including_zero' and ddof == @ddof"
        ).threshold.iloc[0]
        s = ranking(effects.query("version == 'corrected'"), core, universe, gate207)
        s.to_csv(output / f"ranking_Washington207_ddof{ddof}.csv", index=False)
        print("ddof", ddof, "main retained", len(r), "207 retained", len(s))
        print("GPX3 main:", r[r.target == "GPX3"].to_dict("records"))
        print("GPX3 207:", s[s.target == "GPX3"].to_dict("records"))
    print(threshold_compare.to_string())
    print("Raw/core comparison rows:", len(count_check), "maximum count difference:", count_check.raw_minus_core.abs().max())


if __name__ == "__main__":
    main()
