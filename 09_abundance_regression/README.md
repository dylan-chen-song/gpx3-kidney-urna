# Abundance and gene-attribute regressions (Methods 5.3, Supplementary Results S3.6 and S4.2)

- `work/panel_sign_check.py`: abundance coefficient at each filtering step (Methods 5.3, S3.6). Run it from this folder. It reads the setup in `work/check_celllike_stages.py`.
- `GPX3_class/src`: annotation, panel regressions and ten-fold cross-validation (S4.2).
- `GPX3_127_9/src`: models for the 127-gene and 9-gene lists, including Firth logistic regression (`firth.py`).

The scripts read intermediate tables from `02_urna_classification` and `03_unexplained_urna` that are not included. Set `PROJECT` to the folder that holds `GPX3_127_9`.
