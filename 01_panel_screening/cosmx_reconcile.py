"""Reconcile the recovered CosMx aggregation against corrected input tables."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd


PUBLISHED_THRESHOLDS = {
    "Slide1A": 8422.9, "Slide2A": 6702.3, "Slide3A": 9533.8,
    "Slide4A": 6744.9, "Biopsy_1-3": 1936.5, "Biopsy_4-6": 3117.5,
    "Biopsy_7-9": 2253.9, "Nephrectomy1-4": 3886.9, "MTB1": 30284.0,
}


def packages(root):
    cal = root / "gpx3_slide2A_replication"
    ed = root / "gpx3_independent_dataset/corrected_rerun"
    result = [
        (f"Slide{i}A", "Calgary", cal, f"slide{i}A_allFOV")
        for i in range(1, 5)
    ]
    for name, stem in [
        ("Biopsy_1-3", "GSM8020736_Biopsy_1-3"),
        ("Biopsy_4-6", "GSM8020737_Biopsy_4-6"),
        ("Biopsy_7-9", "GSM8020738_Biopsy_7-9"),
        ("Nephrectomy1-4", "GSM8020739_Nephrectomy1-4"),
        ("MTB1", "GSM8554642_KidneymultitissueblockAkileshReprodMTB1"),
    ]:
        result.append((name, "Washington" if name == "MTB1" else "Edinburgh", ed, stem))
    return result


def ranking(effects, totals, universe, thresholds, subset=None):
    counts = totals[totals.target.isin(universe)].copy()
    counts["pass_gate"] = counts.total_n > counts.pkg.map(thresholds)
    retained = counts.groupby("target").pass_gate.sum().loc[lambda s: s == 9].index
    selected = effects[effects.target.isin(retained)].copy()
    selected["rank_in_pkg"] = selected.groupby("pkg").excess_pp.rank(
        ascending=False, method="min"
    ).astype(int)
    if subset is not None:
        selected = selected[selected.pkg.isin(subset)]
    out = selected.groupby("target").agg(
        mean_excess_pp=("excess_pp", "mean"),
        min_excess_pp=("excess_pp", "min"),
        worst_rank=("rank_in_pkg", "max"),
        positive_packages=("excess_pp", lambda x: int((x > 0).sum())),
        packages=("pkg", "nunique"),
    ).reset_index().sort_values("mean_excess_pp", ascending=False)
    out.insert(0, "rank", np.arange(1, len(out) + 1))
    return out.reset_index(drop=True)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="results")
    ap.add_argument("--output", required=True)
    args = ap.parse_args(argv)
    root, output = Path(args.root), Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    universe = pd.read_csv(
        root / "gpx3_independent_dataset/corrected_rerun/genome_wide_excess_ranking.csv"
    ).target.tolist()
    effects, totals, inputs = [], [], []
    for pkg, lab, base, stem in packages(root):
        corepath = base / f"per_gene_core_{stem}.csv"
        core = pd.read_csv(corepath)
        assert core.target.is_unique and core.total_n.notna().all()
        totals.append(core.assign(pkg=pkg)[["target", "pkg", "total_n", "outside_n"]])
        inputs.append(corepath)
        for version in ["source_executed", "corrected"]:
            directory = base / "corrected_rerun" if lab == "Calgary" and version == "corrected" else base
            path = directory / f"local_excess_{stem}.csv"
            table = pd.read_csv(path).query("block_um == 64").copy()
            assert table.target.is_unique
            table = table[table.target.isin(universe)]
            table["pkg"], table["lab"], table["version"] = pkg, lab, version
            effects.append(table)
            inputs.append(path)
    effects, totals = pd.concat(effects, ignore_index=True), pd.concat(totals, ignore_index=True)
    effects.to_csv(output / "gene_package_input_versions.csv", index=False)
    totals.to_csv(output / "gene_package_core_counts.csv", index=False)
    official = pd.read_csv(
        root / "gpx3_independent_dataset/corrected_rerun/genome_wide_excess_ranking.csv"
    )
    for version in ["source_executed", "corrected"]:
        frame = effects[effects.version == version]
        full = frame.groupby("target").excess_pp.mean()
        difference = official.set_index("target").mean_excess - full
        if version == "corrected":
            assert difference.abs().max() < 1e-10, difference.abs().nlargest()
        ranks = ranking(frame, totals, universe, PUBLISHED_THRESHOLDS)
        ranks.to_csv(output / f"ranking_{version}_published_thresholds.csv", index=False)
        external = [p[0] for p in packages(root) if p[1] != "Calgary"]
        ranking(frame, totals, universe, PUBLISHED_THRESHOLDS, external).to_csv(
            output / f"ranking_{version}_external5.csv", index=False
        )
        if version == "source_executed":
            published = pd.read_csv(root / "gpx3_v7_sources/gpx3_negprobe_filter/ranking_v1_all9.csv")
            merged = ranks.merge(published, on="target", validate="one_to_one")
            assert len(merged) == len(published) == 276
            assert np.max(np.abs(merged.mean_excess_pp - merged["平均超额"])) < 1e-10
        print(version, ranks[ranks.target == "GPX3"].to_dict("records"))
    gpx = effects[effects.target == "GPX3"].pivot(
        index="pkg", columns="version", values="excess_pp"
    ).reset_index()
    gpx["corrected_minus_source_pp"] = gpx.corrected - gpx.source_executed
    gpx["contribution_to_nine_package_mean_pp"] = gpx.corrected_minus_source_pp / 9
    gpx.to_csv(output / "gpx3_difference_decomposition.csv", index=False)
    inventory = []
    for path in sorted(set(inputs)):
        inventory.append({
            "path": str(path), "bytes": path.stat().st_size,
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        })
    pd.DataFrame(inventory).to_csv(output / "input_table_manifest.csv", index=False)
    print("Mean correction pp:", gpx.corrected_minus_source_pp.mean())


if __name__ == "__main__":
    main()
