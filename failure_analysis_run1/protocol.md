# Run 1 protocol: failure analysis and baseline comparison

Written 2026-11-30, before the analyses below were computed.
**Not blind:** point estimates from the pilot (flag rates of the checker, top cosine, cosine + peaks and
top-two gap on these same cases) had already been seen.

## Question
Given library matches for a feature, does GNPS2-AnnEx flag wrong or over-specific annotations better than
simple rules, at an acceptable false-flag rate?

## Scope
Failure analysis and baseline comparison only. Zero improvement iterations: no change to scoring code,
rules, thresholds, splits or manuscript. Hypotheses may be stated; they are not tested.
No new downloads, job submission or data upload. PubChem requests from the app are answered locally
(InChI to SMILES with RDKit).

## Data
Development tier only: the 70 pilot queries (50 main, Orbitrap; 20 lipid, QTOF), positive mode, searched
with the local LibrarySearch_Rust engine (does not reproduce GNPS2 exactly: same class 171/185).
Query source libraries are excluded from the search. No validation or locked test data are touched.
These compounds and their Murcko scaffolds are recorded for exclusion from later tiers.

## Truth
Tier 3: library spectra held out by source (the source library's structure label). No retention time.
Annotations are at best Schymanski level 2a / MSI level 2. Truth is not taken from the tool or search.
Levels: molecular formula; planar structure (InChIKey block 1); full InChIKey (descriptive only, since
MS/MS is not expected to resolve stereochemistry); lipid class, sum composition, chains.

## Case sets
- Primary (P3): unchanged spectra plus "correct compound removed".
- P1: unchanged only.
- Stress (descriptive): other pilot variants except noise (swamps lipid spectra), fragment shift
  (inside tolerance). Chimeras and decoys have known design limits.
Cases with no hit are counted and excluded; annotations without a structure are counted and excluded
from correct/wrong.

## Methods (flag score: higher = more suspicious)
| id | flag score |
|---|---|
| checker | 100 - confidence score |
| cosine | 1 - best cosine of the annotated structure |
| cosine_peaks | 1 - best cosine x min(matched peaks, 6)/6 of that hit |
| entropy | 1 - best weighted entropy similarity of the annotated structure's hits (peaks above precursor-1.6 removed, 1% noise floor, 0.02 Da) |
| gap | -(best cosine of annotated structure - best cosine of any other structure); gap = 1 if none |
| agree3/5/10 | 1 - share of top-N structured hits with the annotated structure (agree10 is primary) |
In silico rank (SIRIUS, MS2Query): not run, untested.

## Designs
- B (primary): every flag score judges the same annotation (the checker's). Isolates the flagging signal.
  Repeated with the top-cosine hit as the shared annotation.
- A: each system judges its own annotation (checker: its own; entropy: the most entropy-similar hit among
  the retrieved top 10; others: top-cosine hit).

## Metrics
ROC curve (wrong flagged against correct flagged), AUC, and wrong flagged at false-flag rates of 10%, 20%
and the checker's own "not consistent" rate (linear interpolation on the ROC curve). 95% intervals: 2,000
bootstrap resamples of compounds. Paired AUC differences, checker minus baseline, from the same resamples.
No multiple-comparison correction; intervals are descriptive.
Calibration: share correct in each evidence class. Subgroups: arm/instrument, fragment count (<=6, >6),
selection group, number of libraries supporting the annotation (1, 2, 3+).
A subgroup with fewer than 5 wrong or 5 correct cases is reported as counts only.

## Pre-set reading
"Better" than a baseline means the paired 95% interval of the AUC difference lies above zero in design B.
"Worse" means it lies below zero. Anything else is "not distinguished".

## Stop conditions
Rescored results differ from the pilot; a library hit duplicates a query spectrum; truth is ambiguous
for a case that drives a conclusion.

## Leakage check (done before analysis)
Top-20 query peaks compared with every unchanged-spectrum hit: some hits share fragment m/z values, but
intensity ratios differ widely (coefficient of variation >= 0.5), so no duplicated spectrum was found.
