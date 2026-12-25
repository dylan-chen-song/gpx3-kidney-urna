"""Reproduce sampled boundary distances, explicitly reporting both 15/15.5 um."""
import argparse
from pathlib import Path
import time

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import shapely
from shapely.geometry import Polygon
from xenium_repair import unpack


def densify(xy, step):
    output = []
    for i, a in enumerate(xy):
        b = xy[(i + 1) % len(xy)]
        n = max(int(np.hypot(*(b - a)) / step), 1)
        for t in np.linspace(0, 1, n, endpoint=False):
            output.append(a + t * (b - a))
    return np.asarray(output)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--gsm", default=None, help="Optional single-slide pilot")
    args = ap.parse_args(argv)
    out = Path(args.output)
    all_cells, summaries = [], []
    for path in sorted(Path(args.raw).glob("*_cell_boundaries.parquet.gz")):
        if args.gsm and not path.name.startswith(args.gsm + "_"):
            continue
        started = time.monotonic()
        gsm, slide = path.name.split("_")[:2]
        cb = pq.read_table(unpack(path)).to_pandas()
        nb = pq.read_table(unpack(Path(str(path).replace("_cell_boundaries", "_nucleus_boundaries")))).to_pandas()
        ids = cb.cell_id.unique()
        selected = np.random.default_rng(0).choice(ids, size=min(2500, len(ids)), replace=False)
        # groupby preserves each polygon's original vertex order.
        cgroups = {k: v[["vertex_x", "vertex_y"]].to_numpy() for k, v in cb[cb.cell_id.isin(selected)].groupby("cell_id", sort=False)}
        ngroups = {k: v[["vertex_x", "vertex_y"]].to_numpy() for k, v in nb[nb.cell_id.isin(selected)].groupby("cell_id", sort=False)}
        del cb, nb
        rows = []
        for cid in selected:
            record = {"gsm": gsm, "slide": slide, "cell_id": cid, "status": "ok"}
            c, n = cgroups.get(cid), ngroups.get(cid)
            if c is None or n is None or len(c) < 3 or len(n) < 3:
                record["status"] = "missing_or_short_polygon"
            else:
                nucleus = Polygon(n)
                record["cell_polygon_initially_invalid"] = not Polygon(c).is_valid
                record["nucleus_initially_invalid"] = not nucleus.is_valid
                if not nucleus.is_valid:
                    nucleus = nucleus.buffer(0)
                if nucleus.is_empty:
                    record["status"] = "empty_nucleus_after_repair"
                else:
                    for step in [2.0, 0.5]:
                        points = shapely.points(densify(c, step))
                        record[f"max_distance_step_{step}"] = float(shapely.distance(points, nucleus.boundary).max())
            rows.append(record)
        results = pd.DataFrame(rows)
        all_cells.append(results)
        for step in [2.0, 0.5]:
            values = results.loc[results.status == "ok", f"max_distance_step_{step}"].to_numpy()
            summaries.append({
                "gsm": gsm, "slide": slide, "sampling_step_parameter_um": step,
                "n_sampled": len(selected), "n_tested": len(values),
                "n_failed": int((results.status != "ok").sum()),
                "n_nucleus_initially_invalid": int(results.nucleus_initially_invalid.fillna(False).sum()),
                "n_cell_polygon_initially_invalid": int(results.cell_polygon_initially_invalid.fillna(False).sum()),
                "median": np.median(values), "p99": np.percentile(values, 99),
                "p999": np.percentile(values, 99.9), "maximum": values.max(),
                "fraction_gt_15um": (values > 15).mean(),
                "fraction_gt_15_5um": (values > 15.5).mean(),
            })
        print("GEOMETRY_COMPLETE", gsm, "tested", int((results.status == "ok").sum()), "seconds", round(time.monotonic() - started, 2), flush=True)
    pd.concat(all_cells, ignore_index=True).to_csv(out / "sampled_cell_boundary_distances_all9.csv", index=False)
    pd.DataFrame(summaries).to_csv(out / "boundary_distance_check_all9_both_thresholds.csv", index=False)


if __name__ == "__main__":
    main()
