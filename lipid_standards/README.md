# Lipid test on authentic standards (MetaboLights MTBLS1861)

Rules fixed in advance are in `protocol.md`; results are in `report.md`.

The raw files are not included. They are public in MetaboLights MTBLS1861, and `data_manifest.tsv` lists their checksums.
The feature tables, MS/MS spectra and library search results in `pos/` and `neg/` are included.

## Order of steps
1. `python assign.py` assigns features to standards by precursor mass.
2. `python prep_hits.py` filters the search results.
3. `python evaluate_lipids.py --app-repo /path/to/NextGenWebApps` scores with the web application
   (`--variant` selects another filtered hit table).
