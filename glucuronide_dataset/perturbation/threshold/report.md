# Minimum cosine 0.5 / 0.6 / 0.7 (exploratory, 2026-12-08)

Run after the 0.7 library-search results were known. Since 2026-12-08 the 0.7 results here are the main analysis in the paper (user decision: same workflow as the original glucuronide jobs); 0.5 and 0.6 are exploratory.
Searches: Everything Bagel library search, min cosine 0.5, top k 1000; neg `5fc2de9aabfb4d4cba3827e67500e38e`,
pos `12b61864b00c4915bea3db6734d9a905`. Top 10 hits per spectrum kept (as in the original jobs), then filtered by
threshold. Code: `fetch.py`, `analyze_threshold.py`; tables in `results/`. Grading and rule as in `../analyze.py`.

## Checks
- Control at 0.7 against the original Everything Bagel evaluation: same label 99.3% neg / 98.7% pos; same
  planar-structure correctness 98.5% / 98.9%.
- Engines at 0.7 (Everything Bagel vs library search, all variants except removed): both return a hit for the same
  spectra (13 exceptions, Everything Bagel only); top cosine identical for 98.5%; same label 94.2% neg / 95.4% pos;
  same top structure 97.2% / 92.9%, and 289 of the 295 differences are ties in cosine. Scores differ by more than
  1 point for 56% and more than 10 points for 2%; which hit-table field causes this was not traced.

## Spectra with no hit (0.7 -> 0.5)
| variant | pos | neg |
|---|---|---|
| loss25 | 117 -> 65 | 67 -> 46 |
| loss50 | 274 -> 176 | 156 -> 114 |
| noise150 | 201 -> 176 | 143 -> 127 |
| chimera50 | 241 -> 99 | 124 -> 68 |

## Planar-structure flagging, 22 mode-variant comparisons (control included, frag015 empty)
| threshold | app above cosine | app below cosine | above gap | below gap | median AUC app / cosine / gap |
|---|---|---|---|---|---|
| 0.5 | 10 | 1 | 2 | 1 | 0.66 / 0.56 / 0.66 |
| 0.6 | 9 | 0 | 2 | 1 | 0.66 / 0.55 / 0.66 |
| 0.7 | 9 | 0 | 2 | 1 | 0.66 / 0.56 / 0.66 |

- The library-search run at 0.7 gave 7 above cosine; several comparisons sit close to the boundary.
- Above the gap: correct compound removed (both modes). Below the gap: neg prec7. Below cosine at 0.5: pos prec7.
- App and top cosine still choose almost the same structure (differences -1.6 to +1.5 points).
- Default labels barely change with the threshold; +7 ppm still flags 72-73% (neg) and 84-85% (pos) of correct structures.

## Newly recovered spectra (hit only below 0.7; removed variant excluded)
| mode, threshold | spectra | planar correct (app / top) | wrong labelled consistent | correct labelled consistent |
|---|---|---|---|---|
| pos 0.5 | 396 | 77.3 / 78.3% | 22% | 52% |
| neg 0.5 | 180 | 79.4 / 80.0% | 19% | 46% |

Recovered hits are about as often correct as the others, but the app labels only about half of the correct ones
"Consistent evidence". Per-variant AUCs here rest on few wrong answers (2 above and 2 below cosine of 11).

## Predictions made before the run
| prediction | outcome |
|---|---|
| more spectra get hits | yes, mainly for peak loss and chimeras |
| cosine AUC improves | no (median 0.56 at both 0.7 and 0.5) |
| app beats cosine in fewer than 7 comparisons | no (10 at 0.5, 9 at 0.7 on the same engine) |
| gap at least as good as app except when the correct compound is removed | yes |

## Limits
As in `../report.md`: simulated damage, shared compounds across variants and thresholds, no multiple-comparison
correction. Top 10 was applied before removing the correct compound, so no lower-ranked hit refills the list.

## Regrading (2026-12-28)
Rerun with the corrected reference structures and the grading rule of `../../scripts/evaluate.py` (see `../report.md`). Numbers above are
the regraded ones; no conclusion changed.
