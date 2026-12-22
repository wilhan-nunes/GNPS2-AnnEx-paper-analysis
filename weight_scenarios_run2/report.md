# Run 2: weight and query-match scenarios

Development data only (70 pilot compounds). Rules fixed in protocol.md and approved before running.
The app was not changed. S0 reproduced the app in all 578 cases.

## Summary
- No scenario reached top cosine alone on the primary set (AUC 0.85).
- Weight-only changes (A1-A5) moved AUC by 0.01-0.03; every interval against S0 includes zero.
- Query-match ideas helped more: separation term (B1) and choosing the structure by entropy similarity (B6e).
- All gains are small relative to their uncertainty, in-sample, and from 26 wrong cases (5 on unchanged spectra).

## Primary set (26 wrong, 44 correct for S0)
| Scenario | AUC | AUC - S0 [95%] | Wrong flagged at 10% / 20% | At cutoff 80: wrong, correct flagged | Rule |
|---|---|---|---|---|---|
| S0 current | 0.70 | | 0.12 / 0.42 | 15, 19 | reference |
| A1 | 0.71 | +0.01 [-0.01, 0.04] | 0.08 / 0.42 | 15, 17 | fails |
| A2 | 0.73 | +0.03 [-0.00, 0.06] | 0.15 / 0.46 | 15, 16 | candidate |
| A3 | 0.71 | +0.01 [-0.01, 0.03] | 0.12 / 0.46 | 16, 19 | fails |
| A4 | 0.73 | +0.03 [-0.00, 0.06] | 0.12 / 0.49 | 15, 15 | fails |
| A5 | 0.71 | +0.01 [-0.03, 0.05] | 0.15 / 0.46 | 22, 23 | candidate |
| B1c | 0.74 | +0.04 [0.00, 0.09] | 0.12 / 0.46 | 18, 11 | fails |
| B1e | 0.74 | +0.04 [0.00, 0.08] | 0.17 / 0.42 | 18, 11 | fails |
| B2c | 0.71 | +0.01 [-0.00, 0.02] | 0.12 / 0.46 | 15, 19 | fails |
| B2e | 0.73 | +0.03 [-0.00, 0.07] | 0.15 / 0.39 | 17, 19 | fails |
| B3c | 0.70 | 0 | 0.12 / 0.42 | 15, 19 | fails |
| B3e | 0.71 | +0.01 [0.00, 0.03] | 0.12 / 0.42 | 17, 19 | fails |
| B4c | 0.70 | +0.00 [-0.02, 0.02] | 0.12 / 0.42 | 19, 20 | fails |
| B4e | 0.71 | +0.01 [0.00, 0.03] | 0.12 / 0.42 | 18, 19 | fails |
| B5 | 0.72 | +0.02 [0.00, 0.05] | 0.12 / 0.42 | 20, 19 | fails |
| B6c (29 wrong, 43 correct) | 0.73 | +0.03 [0.00, 0.08] | 0.24 / 0.48 | 18, 18 | "supported", rejected below |
| B6e (26 wrong, 46 correct) | 0.75 | +0.05 [-0.01, 0.11] | 0.27 / 0.58 | 17, 19 | candidate |
| Top cosine | 0.85 | +0.15 [-0.04, 0.30] | 0.73 / 0.81 | | |

Intervals are not corrected for 16 comparisons; lower limits that round to 0.00 are within 0.005 of zero.

## Unchanged and stress spectra (AUC)
| | S0 | A2 | A4 | B1c | B1e | B2e | B6c | B6e | Cosine |
|---|---|---|---|---|---|---|---|---|---|
| Unchanged (5 wrong) | 0.57 | 0.62 | 0.63 | 0.65 | 0.71 | 0.70 | 0.67 | 0.71 | 0.77 |
| Stress | 0.55 | 0.56 | 0.56 | 0.59 | 0.61 | 0.61 | 0.68 | 0.64 | 0.66 |

On stress spectra B1c, B1e and B2e have intervals against S0 above zero (+0.04, +0.07, +0.06).

## Reading of the pre-set rule
- **B6c** meets "supported" but makes more wrong annotations (primary 26 to 29, unchanged 5 to 7, stress 32 to 44);
  part of its AUC gain comes from creating errors that are easy to flag. The rule did not guard against
  annotation accuracy. **Do not adopt.**
- **B6e** (candidate): wrong annotations on unchanged spectra 5 to 4 (fixes queries 4, 13, 49; breaks 10; adds a
  wrong one on 16). Primary set wrong 26 to 26, correct 44 to 46; stress wrong 32 to 33.
- **B1c/e fail** the rule (no gain at one of the two false-flag levels; 0.01 loss with 3+ libraries), although at
  the app's cutoff they flag 3 more wrong and 8 fewer correct answers, and wrong "consistent" cases fall from 11 to 8.
- **A2, A5** are candidates on a difference of one wrong case at each level. A5 resolves 7 of the 11
  wrong-"consistent" cases only by lowering scores generally (4 correct answers lose "consistent"; no gain over S0
  at the same false-flag rate).
- **B3, B4, B5**, derived from the run 1 failures, add little even in-sample.

## Weight search (230,230 vectors)
| | Held-out: AUC | wrong / correct flagged, target 10% | target 20% |
|---|---|---|---|
| S0 | 0.70 | 0.15 / 0.12 | 0.46 / 0.21 |
| Fitted weights | 0.76 | 0.54 / 0.23 | 0.66 / 0.27 |

Held-out correct-flag rates overshoot the targets. Against the S0 curve at the same realized rates, the gain is
+0.04 and +0.11 of wrong answers. In-sample the objective rose from 0.27 to 0.69, mostly optimism. No interval.
Fitted weights are unstable (libraries 0-0.60, separation 0.05-0.60 across folds). In every fold structure
agreement and Tanimoto stayed at or below 0.15 and consistency at or below 0.10. **Not a weight set to adopt.**
Even fitted weights stay below top cosine.

## Added after seeing results: m/z penalty (posthoc.py)
| Primary set | AUC | Wrong flagged at 10% / 20% |
|---|---|---|
| Max cosine only, no penalty (equals top cosine) | 0.85 | 0.73 / 0.81 |
| Max cosine only, with penalty as run | 0.82 | 0.15 / 0.72 |
| Max cosine only, lipids at 15 ppm | 0.85 | 0.29 / 0.85 |
| S0 as run / lipids at 15 ppm / no penalty | 0.70 / 0.71 / 0.71 | 0.12, 0.19, 0.19 / 0.42, 0.42, 0.46 |

The x0.7 step puts some correct answers at the top of the flag ranking, which uses up a 10% false-flag budget.
It is not the main limit on S0.

**Correction to runs 1 and the pilot:** the lipid (QTOF) queries were scored with the Orbitrap 5 ppm tolerance.
At the Q-TOF 15 ppm preset 2 correct lipid answers would not be penalised. The effect on S0 is small.

## Claims
| Claim | Status |
|---|---|
| Re-weighting the current components fixes isomer errors | Not supported |
| Using how well each structure matches the query improves on the current score | Suggested (B1, B6e); in-sample |
| Any variant here beats top cosine at flagging | Not supported |
| Any variant is ready to adopt | Not supported; needs unseen compounds |

## Limitations
In-sample (B3-B5 derived from these failures; weights and variants compared on the same 70 compounds); 16
scenarios without multiplicity correction; library-label truth; local search engine; positive mode;
removed-compound cases favor query-match signals; combinations such as B6e + B1 were not in the protocol and
were not run.

## Reproduce
`python -I -B extract.py --app-repo <NextGenWebApps>`, `scenarios.py`, `posthoc.py`.
