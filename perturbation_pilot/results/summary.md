# Perturbation pilot, 2026-11-30 (local search engine; not GNPS2 search results)

50 non-lipid + 20 lipid library spectra, 12 spectral variants plus a "correct compound removed" analysis.
Rules: current web app defaults. Details in analysis_report.txt and *.tsv.

Design problems found; fix before any final run
- noise: peak count scaled to all raw peaks, which swamped lipid spectra (no hits in 20/20 at both levels).
- fragment shift of 0.01 Da is inside the 0.02 Da tolerance, so it tests nothing.
- chimeras: no co-isolatable partner for 31 of 70 queries (partners drawn from the source library only).
- decoys: 49/50 non-lipid decoys had no hit, so they barely exercise the checker.
- lipids: PNNL supplies most hits and has no structures.
- levels were compared at the first InChIKey block; stereoisomers count as correct.
