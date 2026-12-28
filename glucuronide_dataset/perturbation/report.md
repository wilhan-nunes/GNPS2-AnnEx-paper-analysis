# Perturbation test on the glucuronide library: results (2026-12-07)

**Superseded as the main analysis (2026-12-08):** the paper now uses the Everything Bagel search at 0.7 (`threshold/`), the workflow of the original glucuronide jobs. This library-search run is reported as a comparison.

Protocol: `protocol.md` (written before the search). Tables: `results/accuracy.csv`, `results/flagging.csv`,
`results/per_query.csv`. Searches: neg `e65084a756844fcf973ab229147f8d61`, pos `12663fe043e04c509d86b029e57ceb89`
(the neg job's description may carry the pos file name; it was renamed after submission).

## Control
The library-search workflow reproduces the original Everything Bagel job closely: correct formula and planar
structure within 0.4 points, same confidence label for 95% of features.

## Damage mainly removes hits
| variant | no hit, pos (of queries) | no hit, neg | median change in top cosine, pos / neg |
|---|---|---|---|
| loss25 | 117 / 468 | 70 / 267 | -0.04 / -0.02 |
| loss50 | 274 / 468 | 156 / 267 | -0.10 / -0.09 |
| noise150 | 201 / 468 | 143 / 267 | -0.07 / -0.07 |
| chimera50 | 241 / 382 | 124 / 177 | -0.21 / -0.18 |
| frag015 | 463 / 468 | 267 / 267 | not informative: shift exceeds the 0.01 Da tolerance |

The percentage correct among surviving hits does not fall for most variants, but the surviving spectra are a
selected, easier set, so those percentages are not comparable across variants.

## Choosing the annotation
The app and top cosine give nearly the same answers in every variant (differences of -0.8 to +1.5 points for planar
structure). One interval lies above zero (neg frag008, +1.5 [0.4, 3.0]). The difference is too small to matter.

## Flagging wrong structures (AUC; 0.5 = chance)
Variants where the paired interval of (app - cosine) lies above zero:

| mode | variant | app | cosine | gap | app - cosine [95% CI] | wrong / correct |
|---|---|---|---|---|---|---|
| neg | loss25 | 0.62 | 0.40 | 0.75 | 0.22 [0.08, 0.37] | 39 / 156 |
| neg | jitter | 0.69 | 0.50 | 0.70 | 0.19 [0.08, 0.31] | 50 / 202 |
| neg | chimera25 | 0.72 | 0.49 | 0.70 | 0.22 [0.04, 0.40] | 21 / 100 |
| neg | removed | 0.71 | 0.57 | 0.55 | 0.15 [0.08, 0.22] | 88 / 207 |
| pos | loss50 | 0.69 | 0.56 | 0.71 | 0.13 [0.01, 0.24] | 33 / 161 |
| pos | chimera25 | 0.73 | 0.59 | 0.70 | 0.14 [0.04, 0.24] | 51 / 254 |
| pos | chimera50 | 0.69 | 0.52 | 0.66 | 0.17 [0.03, 0.31] | 30 / 109 |

- 7 of 22 mode-variant comparisons (control included) meet the rule; none is below zero.
- The gain comes mostly from cosine losing information (toward 0.5) while the app stays near its control value
  (0.63 neg, 0.66 pos). A likely reason is that damage lowers cosine unevenly while agreement among hits is less
  affected; this was not tested.
- Against the cosine gap, the app is better only when the correct compound is removed (neg +0.17 [0.09, 0.24],
  pos +0.17 [0.12, 0.23]) and worse in neg noise50, noise150 and prec7.
- Formula-level errors are too few (0-20 per variant) to compare.

## Failures
- **Precursor +7 ppm.** The search returns the same hits, but the 5 ppm step penalty then flags 86% of correct
  structures in positive mode (control 25%) and 73% in negative (control 32%). AUC falls to 0.62 / 0.47.
- **Correct compound removed.** About 44% of the replacement (wrong) annotations are still labelled
  "Consistent evidence" (flagged: 56% pos, 57% neg).
- **Added noise, negative mode.** noise150 flags 25% of wrong and 37% of correct structures (16 wrong).

## Against the expected outcome
Expected: no clear advantage for the app. This held for choosing annotations and against the cosine gap. It did not
hold against cosine alone for flagging, where the app was better in several degraded variants.

## Limits
Simulated damage is not real poor-quality data. No correction for multiple comparisons, and variants share the same
compounds, so the seven results are not independent. Negative mode has few wrong answers in several variants.
Truth is the expected product of the reaction library, not an authentic standard. The score was not changed.

## Analysis fix made after the first run
The script could not locate the app's selected hit for one hydrate entry, and this workflow appends the collision
energy to some compound names. It now matches on the app's own per-hit structure key and ignores that suffix.
Grading rules are unchanged.

## Regrading (2026-12-28)
Correctness is now graded exactly as in `../scripts/evaluate.py` (accepted structures are read from its output), after the
malformed nitro SMILES of 4-nitrobenzoic acid and nifedipine in the compound lists were corrected there. Before, any structure
sharing the compound's name was accepted. The tables and numbers above are the regraded ones; no conclusion changed.
