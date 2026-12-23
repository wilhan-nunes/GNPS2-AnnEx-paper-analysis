# XCMS interoperability test

Shows that output from XCMS and MetaboAnnotation can be scored through the web application's local-file upload. It is not
an accuracy benchmark. Settings and deviations are in `protocol.md`; results are in `results/`.

The raw runs (`files_analysed.txt`, MassIVE MSV000102790) and the library MGF files
(`../perturbation_pilot/data/libraries`) are not included. Run from this folder:

1. `Rscript run_xcms.R <folder with the mzXML files> results` (also needs the R package RANN)
2. `python -I -B score_app.py --app-repo /path/to/NextGenWebApps --input results --out results/scores.csv`
3. `python -I -B evaluate.py results`
