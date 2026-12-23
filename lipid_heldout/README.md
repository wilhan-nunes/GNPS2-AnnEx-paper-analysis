# Held-out lipid test (library spectra held out by source)

Rules fixed in advance are in `protocol.md`; results are in `report.md`.

Queries (`queries.mgf`, `queries.tsv`) and the search result (`search/library_raw.tsv`) are included. Selecting the queries
again, or redrawing the figure, needs the library MGF files in `../perturbation_pilot/data/libraries/`, which are not
included; their SHA-256 checksums are in `../perturbation_pilot/results/library_checksums.txt`.

## Order of steps
1. `python count_candidates.py` and `python select_queries.py` (need the library files).
2. Everything Bagel library search of `queries.mgf` on GNPS2.
3. `python evaluate.py --app-repo /path/to/NextGenWebApps`
4. `python summarize.py`
5. `python figure_lipids.py` (needs the library files).
