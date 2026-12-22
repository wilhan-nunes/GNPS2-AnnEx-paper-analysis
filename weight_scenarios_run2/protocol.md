# Run 2 protocol: weight and query-match scenarios

Written 2026-12-02, before any scenario was computed.
**Not blind:** the run 1 failures are known, and B3, B4 and B5 were derived from them (in-sample).

## Scope
One round on development data (the 70 pilot compounds, same hits and truth as run 1). No change to the app,
no new downloads, no upload, no validation or test data. The MSMLS standards are not used, so that a future
reassigned benchmark can still serve as validation. The list below is closed: 16 scenarios plus one grid search.

## Similarity of a structure to the query
s(structure) = best cosine among its hits (suffix c), or best entropy similarity (suffix e).
chosen = the annotated structure. other = best s of any different planar structure (InChIKey block 1).

## Scenarios (weights: structure, Tanimoto, consistency, max cosine, shared peaks, libraries)
| id | change | expected before running |
|---|---|---|
| S0 | current: 40 15 20 15 05 05 | reference; must reproduce the app |
| A1 | 25 15 20 30 05 05 | small gain |
| A2 | 20 15 10 45 05 05 | larger gain, closer to cosine |
| A3 | consistency into max cosine: 40 15 00 35 05 05 | small gain; single hits no longer zero on 20 points |
| A4 | agreement halved: 20 08 20 42 05 05 | gain similar to A2 |
| A5 | query-match components up: 30 15 10 25 15 05 | small gain |
| B1c/e | separation term replaces half of agreement: 20 15 20 15 05 05 + 20 x sep; sep = clip(0.5 + (chosen - other)/0.2, 0, 1), 1 if no other | gain on isomer failures |
| B2c/e | score x (1 - 0.3 x min(1, deficit/0.1)), deficit = max(0, other - chosen) | gain where a clearly better structure was passed over |
| B3c/e | cap at 79.9 if deficit > 0.05 | catches queries 13 and 49; little cost |
| B4c/e | cap at 79.9 if a same-formula different structure has s >= chosen - 0.05 | catches 33 and others; flags many correct isomers too |
| B5 | cap at 79.9 if the chosen structure is supported by fewer than 2 libraries | catches 13, 15, 33; costs correct answers |
| B6c/e | annotate the support group holding the most similar structured hit; S0 weights on that group | fewer wrong annotations; flagging unchanged or worse |

Grid search: all weight vectors in steps of 0.05 over the six components plus sep (cosine version), chosen by
mean of wrong flagged at 10% and 20% false flags. 5-fold cross-validation grouped by Murcko scaffold,
repeated 20 times; only held-out performance is read as an estimate.

## Evaluation
Same as run 1: primary set P3 (unchanged + correct removed), every score judging the same annotation (the
app's current one), 95% intervals from 2,000 compound bootstrap resamples, paired against S0 and top cosine.
B6 changes the annotation, so its own annotation is judged and the count of wrong annotations is reported.
Secondary: unchanged only; stress variants (as run 1).
Also at the app cutoff (< 80 = flagged): wrong flagged, correct flagged, and the gain over S0 at the same
correct-flag rate (S0 ROC interpolated).

## Decision rule (default, since none was given; user may change it before any adoption)
A scenario is a **candidate** if on P3 (a) wrong flagged is higher than S0 at both 10% and 20% false flags and
(b) no subgroup with at least 5 wrong and 5 correct (arm, fragments <=6 / >6, supporting libraries 1 / 2 / 3+)
or the unchanged-only set loses more than 0.05 AUC. It is **supported** only if also the paired 95% interval of
the AUC difference against S0 lies above zero. Nothing is adopted into the app on this run.

## Known bias
Removed-compound cases weaken the remaining matches by construction, which favours any query-match signal.
Read P3 together with the unchanged and stress results.
