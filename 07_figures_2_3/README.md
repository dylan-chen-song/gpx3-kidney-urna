# Rebuild scripts for Figures 2 and 3

The scripts, file names and output names in this folder use the earlier numbering: `Figure_1` is Figure 2 in the manuscript and `Figure_2` is Figure 3. Figure numbers in the text below follow the manuscript.

Figure 2 uses two regions, from Calgary fields 1A_066 and 4A_067. In Figure 3, panels A to C come from field 2A_036, panel D compares the total GPX3 count with the P99 of the negative control probes in 18 analysis units, and panel E shows the transcript class composition of 31 units. The charts use the Paul Tol High Contrast colors.

## Rebuilding from the existing inputs

Use Python 3.12 and run these commands from this folder. `rebuild.py` calls the archived scripts of each stage and writes only these two figures. Data, models and images are not included.

    python -m pip install -r requirements.txt
    python rebuild.py /path/to/gpx3 --out ./figures

The argument is either the project root that holds the original `work` and `outputs` folders, or one folder with these files:

- `GPX3_Figures_1-2_v2_CN.pdf`, the archived vector PDF.
- `06_2A_036_ROI01_ABC_paper_light.png` and the `.json` file of the same name, from the brightened export of eight regions.
- `1A_066_A.png`, `1A_066_B.png`, `4A_067_A.png` and `4A_067_B.png`, the four Figure 2 images without embedded letters. When run inside the original project, `prepare_rois.py` crops them again.
- `control_by_probe.csv` and `00_unit.csv.gz`. The prepared inputs of Figure 3D, `negative_probe_totals.csv` and `GPX3_counts.csv`, can be used instead.

The program writes a PDF and a PNG of each figure and `Figure_2D_data.csv` (the data of Figure 3D). It checks the negative-probe thresholds and reports whether the SHA-256 of each PNG matches the archived figure. Both PNG files were reproduced byte for byte in the original project with the pinned versions. PDF identifiers can change between runs.

## Scripts and tools

- `english/extract.py` and `english/build_en.py` use PyMuPDF to separate the vector layers of the original PDF, reset the labels in English and insert the single-field panels. The statistical panels of Figure 2 and the ring charts of Figure 3 reuse archived layers. The scripts that first drew those layers from the data tables were not found.
- `layout/build.py` provides the `recolor` and `verify` functions. `roi_grid.py` arranges the two rows and checks the images with PyMuPDF and Pillow. `palette.py` sets the chart colors. Run directly, the original scripts call other main figures, so use `rebuild.py`.
- `fig2_AE/assemble.py` removes old panels and reletters the rest. `fig2_P99/build.py` recomputes P99 with pandas and NumPy, then draws the log axis, threshold lines, points and text with PyMuPDF. `blurhash` is used only for preview metadata. Intermediate legends in the scripts are not those of the manuscript.
- `roi` holds the export source of the upstream image workbench for reference. The two `batch.cjs` files export the Figure 2 regions without letters and the brightened Figure 3 region. The workbench uses SciPy for Gaussian smoothing, scikit-image for contours, the browser Canvas 2D for drawing, Playwright for batch export, and Swift CoreGraphics and ImageIO for composition. It depends on the original data cache, region annotations and macOS, and is not needed when the files above are available. `roi/build.py` is a copy of the workbench `src/build.py` and keeps the original relative paths.
