# Optically dark areas (Supplementary Results S2.5)

- `region_masks`: candidate selection, zone definition and mask coverage. `raw.py` and `tx.py` read the original images and transcript tables.
- `polarity`: direction of GPX3 transcripts relative to dark areas around proximal tubule nuclei.
- `check_dark_regions.py`: recomputes the summary of the 18 F010 outlines and the 52 areas from the archived count tables. It takes the folder with those tables as its argument.

The scripts that first counted transcripts in the 18 F010 outlines and the 52 areas were not recovered. The images, region tables and count tables are not included.
