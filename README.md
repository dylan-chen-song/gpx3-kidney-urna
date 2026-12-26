# Unassigned transcripts in human kidney imaging-based spatial transcriptomics

Analysis code for the manuscript *Unassigned transcripts in imaging-based spatial transcriptomics carry reproducible, injury-responsive tissue information in the human kidney*.

The study asks whether transcripts outside cell segmentation masks (unassigned RNA, uRNA) carry tissue information. All datasets are public.

## Contents

| Folder | Analysis | Manuscript Methods |
|---|---|---|
| `01_panel_screening` | Mask and polygon handling, registration offsets, per-gene unassigned fraction against the same-grid (64 µm) expectation, panel ranking for CosMx and Xenium | 2, 3 |
| `02_urna_classification` | Transcript parsing, gene hold-out folds, reference expression profiles, local cosine similarity, cell-like versus other uRNA | 4.2, 4.3 |
| `03_unexplained_urna` | Negative-probe P99 threshold, Rayleigh distance fit to the nearest expressing cell, unexplained-uRNA enrichment and ranking for every panel gene | 5.1, 5.2 |
| `04_injury_neighbourhood` | 0–50 µm neighborhoods of reference and injured proximal tubule cells, paired within 30 patients: GPX3 distance curves, all panel genes, paired tests across the 960 shared genes, total transcript count and unexplained uRNA count per center, observed/expected ratio | 6 |
| `05_enrichment` | GO and KEGG over-representation (203/960 and 92/203 genes; cross-study candidate lists against 441 and 82 genes) | 7 |
| `06_urinary_ev` | Urinary extracellular vesicle cohorts, equally weighted signed Stouffer meta-analysis, tissue–urine comparison, Calgary tissue permutation tests | 8 |
| `07_figures_2_3` | Rebuild scripts for Figures 2 and 3 (named Figures 1 and 2 inside the folder, before the workflow scheme became Figure 1). Input images and the archived vector PDF are not included; see the folder README | 9 |
| `08_mesmer_resegmentation` | Mesmer re-segmentation of Calgary fields and mask comparison | 4.1 |
| `09_abundance_regression` | Regression of enrichment on transcript abundance and gene attributes | 5.3 |
| `10_optical_dark_regions` | Optically dark areas and direction analysis | Supplement S2 |
| `11_subcellular_position` | Position of assigned transcripts within cells, cytoplasmic and nuclear fractions | Supplement S2 |
| `12_apex_seq` | Comparison with APEX-seq data | Supplement S4 |
| `13_disease_groups` | Diagnostic groups in the four studies | Supplement S5 |
| `14_figures_4_6` | Layout scripts for Figures 4 to 6, with earlier labels | 9 |

`03` starts from the output of `02`. `04/GPX3_PT_radial` and `04/GPX3_PT_panel` start from the output of `02` and `03`. The counts they produce are included, so the statistics in `04`, `05` and `06` can be recomputed without the raw data. The exceptions are `06_urinary_ev/GPX3_uEV_cohorts`, which needs the public input files, and online KEGG annotation, which changes over time.

Folders `08` to `14` contain source code only. Each has a README that lists the inputs it needs. They were added without being rerun.

### Where the main results are

| Result in the manuscript | File |
|---|---|
| 92 genes whose unexplained uRNA enrichment decreased in both cohorts (Figure 5A) | `04_injury_neighbourhood/GPX3_PT_BH960/results/joint_960.csv`, rows where `both_down` and `all_pass` are true. `both_down.csv` lists 94 genes, before the requirement to pass the filters on all eight slides |
| 86 of these 92 genes with a higher median total count in injured neighborhoods in both cohorts | `04_injury_neighbourhood/GPX3_PT_total_check/down92_total_deltas.csv`, rows where both median changes are positive. Written by `check.py` in the same folder |
| Change in total and unexplained uRNA counts per center (Figure 5F, Supplementary Results S7.3) | `04_injury_neighbourhood/GPX3_PT_total_check/summary.csv`. The paired tests of the unexplained uRNA counts are in `GPX3_uRNA_count_test/results.csv` |
| GO and KEGG terms of the 203 genes that passed the filters on all eight slides | `05_enrichment/GPX3_GO_KEGG_two_steps/results` (`step1_*`) |
| Meta-analysis of the three urine cohorts (Figure 6B) | `06_urinary_ev/GPX3_uEV_joint/results/EV_common.csv`, columns `joint_Z`, `joint_P` and `joint_BH` |

### Not included

- Distance to cell masks in eight fields of Calgary slide 1A (Supplementary Results S1.3)
- Local transcript density around unassigned transcripts (S2.1)
- Transcript counting inside the F010 outlines and the 52 optically dark areas (part of S2.5)
- Grid squares divided by the proportion of injured cells, including the Hamburg HAVCR1 analysis (S6.1, S6.2)
- Urinary EV datasets outside the three diabetes cohorts (S8.1)
- The original scripts that drew some statistical panels of Figure 2 and the ring charts of Figure 3 from the data tables. `07_figures_2_3` reuses their vector layers.

### Terms

Some scripts and tables use earlier names. `extra` or `Other` that passed the filters is *unexplained uRNA* in the manuscript, `inside` is *assigned RNA*, `excess_pp` is *unexplained uRNA enrichment*, and `pkg` or package is a *slide*. In `06_urinary_ev`, `joint` refers to the *meta-analysis* of the three urine cohorts. In `04_injury_neighbourhood`, `joint` refers to the table that combines the two cohorts, and `both_down` marks genes that *decreased in both cohorts*.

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

## Recomputing the statistics

Install the versions in each folder's `requirements.txt` (pandas 2.2.3; pandas 3 fails in one script). Run from inside each folder, in this order.

| Folder | Commands |
|---|---|
| `04_injury_neighbourhood/GPX3_ratio` | `python GPX3_ratios.py --rings` |
| `04_injury_neighbourhood/GPX3_PT_radial` | `python code/verify_reference.py`, `python code/stats.py`, `python code/plots.py` |
| `04_injury_neighbourhood/GPX3_PT_panel` | `python code/first_plot.py`, `python code/evaluate.py`, `python code/summary.py` |
| `04_injury_neighbourhood/GPX3_PT_BH960` | `python code/prepare.py`, `Rscript --vanilla code/run.R results`, `python code/verify.py`, `python code/plot.py` |
| `04_injury_neighbourhood/GPX3_PT_total_check` | `python check.py` |
| `04_injury_neighbourhood/GPX3_uRNA_count_test` | `python test.py` |
| `05_enrichment/GPX3_GO_KEGG_two_steps` | `Rscript --vanilla code/run.R`, `python code/check.py`, `python code/plot.py`, `python code/abundance.py` |
| `05_enrichment/GPX3_GO_KEGG_441_82` | `Rscript --vanilla prepare.R`, `Rscript --vanilla run.R`, `Rscript --vanilla plots.R` |
| `06_urinary_ev/GPX3_uEV_joint` | `python joint.py`, `python check.py`, `python plot.py` |
| `06_urinary_ev/GPX3_tissue_EV_changes` | `python changes.py`, `python plot.py` |

The other folders in `06_urinary_ev` each hold one or two scripts that run the same way.

## Environment

Python 3.12, a C++17 compiler, and R 4.4.3 with edgeR 4.4.0, limma 3.62.1 and clusterProfiler 4.14.0. Python versions are listed in each folder's `requirements.txt`.

## Third-party code

- `*/src/hnswlib`: [hnswlib](https://github.com/nmslib/hnswlib), license included in the folder
- `03_unexplained_urna/inputs/troutpy`: reference copies from TroutPy (Marco Salas et al.), license included in the folder. They are not imported by the scripts.
