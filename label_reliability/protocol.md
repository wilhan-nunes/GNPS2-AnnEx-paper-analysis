# Label reliability and sensitivity to cutoffs and weights

Rules for the user's approval, written before any number is computed. Question: how were the weights and cutoffs
inferred, and what do the labels mean? No change to the app, its weights or its cutoffs.

## Data (existing outputs only; nothing is searched or downloaded)
- Glucuronide reaction library, Everything Bagel at cosine 0.7, one feature per compound: `glucuronide_dataset/data/{pos,neg}_scores.csv`
  (score components and labels) and `evaluation_per_compound.csv` (truth: formula and planar structure; 468 positive, 267 negative).
- Perturbation test, Everything Bagel at 0.7: `glucuronide_dataset/perturbation/threshold/results/per_query.csv` (labels, scores,
  correctness, all variants; components are not stored).
- PlusRise urine dataset: `plusrise_dataset/data/plusrise_app_scores.csv` (1,348 features; no truth, used only for label stability).
- Lipid tests: counts only (too small for intervals).
- Excluded: the 185-standard benchmark (its feature assignment used library matches and will be replaced).

## Analysis 1: how reliable is each label?
- For each dataset and mode, the share of correct annotations (planar structure; formula) in each label, with 95% bootstrap intervals over
  compounds (2,000 resamples, seed 20261210). "Structure unknown" is reported separately and is not graded.
- Reliability by score bin: below 40, 40-55, 55-70, 70-80, 80-90, 90 and above.
- Perturbation conditions are reported per condition and never pooled with the control.
- Rule: the labels are called "ordered" for a dataset only if the correct share falls from consistent to inconclusive to inconsistent
  (point estimates) and the interval of (consistent - inconsistent) lies above zero; otherwise "not ordered". No pooling to make a dataset pass.

## Analysis 2: sensitivity
- Cutoffs: move 80 to 75 or 85, 55 to 50 or 60, and both together; report the share of scored features (not structure unknown) whose label
  changes, for glucuronide positive and negative, PlusRise and each perturbation condition.
- Flagging curve: flagged = score below t for t from 30 to 95 in steps of 5; share of wrong and of correct planar annotations flagged for
  glucuronide positive and negative and for the removed-compound condition; the points t = 55 and t = 80 are marked.
- Weights: each of the six weights changed by +20% and -20% (relative), one at a time, and renormalized (12 scenarios), plus equal weights.
  Scores are recomputed from the exported components with the app formula, for glucuronide and PlusRise only (the perturbation table has no
  components). First check: the recomputed default scores must match the exported scores (at least 99.5% within 0.06 points; changed from 0.05 on 2026-12-10 with the user's approval, because the exported score is rounded to one decimal and the first check gave a maximum difference of 0.052); otherwise stop and ask.
- Measures per scenario: share of labels changed; planar AUC for glucuronide and its change; wrong and correct flagged at the default cutoffs.
- Rule: a setting is called "sensitive" if it changes more than 10% of the labels or the AUC by more than 0.03. Settings are listed, none is adopted.

## Expected outcome (written before running)
Labels are ordered in negative mode but not in positive mode (positive inconsistent share is correct as often as consistent). Moving each
cutoff by 5 points changes about 5-15% of the labels. Changing a single weight by 20% changes fewer than 10% of the labels, and the structure
agreement and cosine consistency weights are the most sensitive. The result is reported whatever it is.

## Limits
Truth is the expected compounds of the reaction library; the AUC is modest (about 0.65), so reliability intervals are wide; the perturbation set
has no components for weight changes; findings describe these datasets only, not a calibration.

## Log
- 2026-12-10: all analyses run; results in `report.md`.
