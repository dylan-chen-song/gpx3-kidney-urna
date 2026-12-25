# Unassigned transcripts in human kidney imaging-based spatial transcriptomics

Analysis code for the manuscript *Unassigned transcripts in imaging-based spatial transcriptomics carry reproducible, injury-responsive tissue information in the human kidney* (working title).

The study asks whether transcripts outside cell segmentation masks (unassigned RNA, uRNA) carry tissue information. All datasets are public.

## Contents

| Folder | Analysis | Manuscript Methods |
|---|---|---|
| `01_panel_screening` | Mask and polygon handling, registration offsets, per-gene unassigned fraction against the same-grid (64 µm) expectation, panel ranking for CosMx and Xenium | 2, 3 |
| `02_urna_classification` | Transcript parsing, gene hold-out folds, reference expression profiles, local cosine similarity, cell-like versus other uRNA | 4.2, 4.3 |
| `03_unexplained_urna` | Negative-probe P99 threshold, Rayleigh distance fit to the nearest expressing cell, unexplained-uRNA enrichment and ranking for every panel gene | 5.1, 5.2 |
| `04_injury_neighbourhood` | GPX3 in 0–50 µm neighbourhoods of reference and injured proximal tubule cells, paired within 30 patients | 6 |
| `05_urinary_ev` | Differential abundance in the three urinary extracellular vesicle cohorts | 8.1 |

`03` starts from the output of `02`. `04/code/make_rings.py` starts from the output of `02` and `03`. The counts it produces are included, so the statistics in `04` run without the raw data.

### Not yet included

- Paired tests across the 960 shared genes, and the GO and KEGG analysis (Methods 6.3, 7)
- Stouffer combination across urinary cohorts, and the tissue–urine comparison (Methods 8.2, 8.3)
- Mesmer re-segmentation (Methods 4.1)
- Regression of enrichment on transcript abundance (Methods 5.3)
- Scripts for the final figures

## Data

| Dataset | Accession | Platform |
|---|---|---|
| Calgary | GSE325587 | CosMx |
| Edinburgh | GSE253439 | CosMx |
| Washington | GSE278766 | CosMx |
| Hamburg | GSE294965 | Xenium |
| Zhao et al. | GSE218929 | Microarray, urinary EV |
| Zhu et al. | PRJNA1021489 | RNA-seq, urinary EV |
| Dwivedi et al. | iScience 2023, 106686, supplementary tables | RNA-seq, urinary EV |

Raw data are not redistributed. Default input paths point to `data/`. Set `GPX3_ROOT`, `PROJECT`, `RAW` or `BASE` for the scripts that read them. The scripts were written for one local directory layout, so a full run from raw data needs path changes. Input manifests with checksums and intermediate files from the original run are not included.

## Quick check

Recompute the GPX3 injury statistics from the included counts (Python 3.12):

```bash
cd 04_injury_neighbourhood
python -m pip install -r requirements.txt
python GPX3_ratios.py          # from per-patient counts, standard library only
python GPX3_ratios.py --rings  # from the distance-ring counts
```

## Environment

Python 3.12, a C++17 compiler, and R 4.4.3 with edgeR 4.4.0 and limma 3.62.1. Python versions are listed in each folder's `requirements.txt`.

## Third-party code

- `*/src/hnswlib`: [hnswlib](https://github.com/nmslib/hnswlib), licence included in the folder
- `03_unexplained_urna/inputs/troutpy`: reference copies from TroutPy (Marco Salas et al.), licence included in the folder. They are not imported by the scripts.
