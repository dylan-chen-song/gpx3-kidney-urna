"""Median total detections of the 203 genes passing all 8 sections vs the other 757 shared genes."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
g = pd.read_csv(ROOT / "inputs" / "gates_8.csv")
g["keep"] = g["keep"].astype(str).str.lower().eq("true")
passed = g.groupby("gene")["keep"].all()
assert (len(passed), passed.sum()) == (960, 203)
g["group"] = g["gene"].map(passed).map({True: "passed_203", False: "other_757"})
t = g.groupby(["pkg", "unit", "group"])["total"].median().unstack()
t["ratio"] = t["passed_203"] / t["other_757"]
t.reset_index().to_csv(ROOT / "results" / "abundance_203_vs_757.csv", index=False)
print(t.round(2))
