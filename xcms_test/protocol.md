# XCMS interoperability test (positive mode)

Settings written before any file was processed. Question: can output from a non-GNPS workflow (here XCMS
with MetaboAnnotation) be scored by the web application? This is a test of the input route, not a new accuracy benchmark.

- Data: 60 of the 305 positive-mode MSMLS runs in MSV000102790 (`raw/*.mzXML`), drawn at random (seed 20261222).
- XCMS: CentWave (ppm 15, peak width 3-30 s, snthresh 10), nearest-peaks grouping (absMz 0.005, absRt 5 s; see the last correction below),
  no retention-time alignment (each run holds a different standard).
- MS/MS: for each feature, the spectrum with the highest total ion current among those assigned to the feature.
  Peaks below 1% of the base peak are removed.
- Library search (MetaboAnnotation `matchSpectra`): the 18 local positive-mode GNPS libraries
  (`../perturbation_pilot/results/library_checksums.txt`), precursor within 10 ppm, fragment tolerance 0.01 Da,
  `MsCoreUtils::gnps` (modified cosine) on square-root intensities, score >= 0.7 and at least 4 matched peaks,
  top 10 hits per feature.
- Scoring: web application (NextGenWebApps commit 25c9999) through its local-file upload, default weights, Orbitrap 5 ppm.
- Reported: files loaded, features with hits, label counts. For features that correspond to the injected standard
  (precursor [M+H]+ or [M+Na]+ within 10 ppm, largest area in that run), the number whose selected structure has the
  standard's first InChIKey block, with the highest-score hit as the comparison.

## Corrections made on the first 14 files, before any result was compared with the standards
- The precursor window of the first export was wider than written (the absolute tolerance also applied to precursors).
  Precursors must now lie within 10 ppm and 0.01 Da; the fragment tolerance is 0.01 Da.
- The library files are reduced to positive-mode spectra within 0.02 m/z of a query precursor before the search (memory).
- Empty fields are written as empty rather than "NA".
- Added before the comparison: a standard counts as scored only if its feature's MS/MS spectrum comes from the standard's
  own run (same rule as in the MSMLS benchmark, where co-eluting standards can share a feature).
- Only 31 of the 60 drawn runs were analysed: MassIVE rate-limited the downloads and then kept refusing. These are the first
  files in name order that could be fetched, so they cluster in the first plate rows and are not a random sample.

## Correction made after the first results had been seen
- The first grouping step (peak density) was wrong for this design. It discards groups supported by too few files, so with one
  standard per file most standards had no feature (43 of 60 runs) although their peaks had been detected. It was replaced by
  nearest-peaks grouping, which keeps every detected peak. Peak picking, library search and scoring settings are unchanged.
  The earlier results (31 and 60 runs) are not reported.
- All 60 drawn runs are analysed. They were fetched over FTP with TLS, so the earlier note about 31 runs no longer applies.
