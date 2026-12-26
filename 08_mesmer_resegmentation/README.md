# Mesmer re-segmentation (Methods 4.1, Supplementary Results S2.1)

- `mesmer_1`: the 33 complete Calgary fields. `find.py` scores candidate regions, `infer.py` runs the Mesmer ONNX model, `masks.py` and `flood.cpp` do the watershed, `quantify.py` compares the two sets of masks transcript by transcript.
- `mesmer_2`: the second set of 20 fields. `zones.py` and `metrics.py` measure mask coverage inside candidate dark areas and in the 10 µm ring outside them.

`commands.sh.txt` in each folder lists the steps in order. The original fluorescence images, transcript files, original mask exports, the table of selected regions (`regions.csv`) and the Mesmer model weights are not included.
