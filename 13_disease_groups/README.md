# Diagnostic groups in the four studies (Supplementary Results S5.1 and S5.2)

- `code/metadata.R`, `code/reconstruct.py`, `code/labels.py`: build the per-specimen inputs. `reconstruct.py` contains the Hamburg donor mapping: each cell of the original segmentation takes the specimen ID of the nearest author-annotated cell on the same slide, without a distance limit, and unassigned transcripts are linked to the nearest cell centroid within 25 µm.
- `code/analyze.py`: group summaries, within-slide permutation tests, Edinburgh clinical correlations and the Washington tissue blocks.
- `code/plot.py`, `code/report.py`, `code/review.py`, `code/compare_previous.py`: figures, report and checks.

Set `GPXROOT`, `ALLGENES` and `R345` to the input folders. The inputs are not included.
