# Perturbation test on the glucuronide library

Rules approved by the user on 2026-12-07, written before any perturbed spectrum was searched.

## Question
When query spectra are degraded, does GNPS2-AnnEx choose or flag annotations better than top cosine?

## Expected outcome (written before running)
No clear advantage for the app: it matches top cosine on clean spectra, did worse than cosine at flagging in the
earlier pilot's stress tests, and most of its components measure agreement among library hits.
The result is reported whatever it is.

## Queries
The 468 positive and 267 negative features of the evaluation (one per compound; truth as in ../scripts/evaluate.py).

## Variants (one change at a time; seed 20261207)
| id | change |
|---|---|
| control | none |
| loss25, loss50 | random 25% / 50% of fragment peaks (m/z < precursor - 1.6) removed |
| noise50, noise150 | peaks added: 50% / 150% of the peak count, uniform m/z from 50 to precursor - 2, intensity 0.5-5% of base peak |
| jitter | every intensity multiplied by exp(N(0, 0.5)) |
| chimera25, chimera50 | mixed with another evaluated spectrum (same mode, precursor within 1 Da, different formula) giving 25% / 50% of total intensity; spectra without a partner are omitted |
| frag008, frag015 | every fragment m/z moved by +/- 0.008 / 0.015 Da (random sign) |
| prec7 | precursor m/z raised by 7 ppm |
| removed | correct compound removed from the control hits (no search needed) |

## Search
GNPS2 library search with the settings of the original jobs: libraries LC/LIBRARY and
LC/LIBRARY-MULTIPLEX-SYNTHESIS, precursor and fragment tolerance 0.01 Da, minimum cosine 0.7, minimum 4 matched
peaks, top 10, precursor and window filters on, no analog search.

## Measures
Per variant and mode: correct formula and planar structure (app and top cosine); spectra with no hit; change in
the top cosine; wrong and correct annotations flagged, with AUC for the app score, the cosine of the selected
structure and the cosine gap; paired 95% intervals from 2,000 bootstrap resamples of compounds.
Variants are compared with the control from the same search, not with the original job.

## Rule
"The app does better" only where the paired 95% interval of (app - cosine) lies above zero.
No change to the score; no tuning on this dataset. No correction for multiple comparisons (stated in the report).

## Limits
Simulated damage is not real poor-quality data. The search workflow differs from the Everything Bagel job;
the control measures that difference.
