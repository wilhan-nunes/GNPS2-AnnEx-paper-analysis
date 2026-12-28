# Label reliability and sensitivity: results (2026-12-10)

Rules: `protocol.md` (tolerance of the reproduction check relaxed from 0.05 to 0.06 points with the user's approval; first check: maximum difference 0.052,
caused by one-decimal rounding of the exported score, no label differences). Code: `analyze.py`; tables in `results/`; full printout `results/log.txt`.

## Analysis 1: correct share per label (planar structure)
- Glucuronide positive (468): consistent 86.0% [82.2, 89.6], inconclusive 52.9% [41.9, 63.2], inconsistent 86.1% [73.9, 96.9] (n = 36). Not ordered
  (consistent - inconsistent -0.1 points [-11.2, +12.7]).
- Glucuronide negative (267): 84.8% [79.4, 89.9], 71.0% [59.3, 81.8], 57.7% [38.7, 76.9]. Ordered (+27.1 [+6.8, +46.9]).
- Score bins: positive 40-55: 86% (n 36), 55-80: 53%, 80-90: 81%, >= 90: 89%; negative rises from 33% (< 40, n 6) to 88% (>= 90).
- Perturbation conditions: ordered in 3 of 22 sets (negative control, negative jitter, positive +7 ppm); removed-compound sets are all wrong by design.
- Formula level: 92-100% correct in every label; the labels carry no signal for formula errors.
- Lipid counts: standards consistent 3/3 correct, inconsistent 2/4; held-out chain-named lipids: no consistent labels.

## Analysis 2a: cutoffs moved by 5 points
Single cutoff: 4.9-10.7% of labels change (glucuronide positive), 5.3-13.5% (negative), 6.1-12.9% (PlusRise); both together up to 15.7-22%. Perturbation sets 0-23%.
The consistent cutoff (85) moves the most labels.

## Analysis 2b: flagging by score threshold
Wrong vs correct flagged at 55: positive 5% vs 8%, negative 20% vs 7%; at 80: positive 48% vs 21%, negative 52% vs 28%.
Removed compound: at 80, 53% vs 20% (positive) and 56% vs 28% (negative). The informative cut is "not consistent" (below 80); the 55 cutoff flags few wrong answers.

## Analysis 2c: weights (recomputed from exported components; glucuronide and PlusRise)
- Each of the six weights changed by +-20%: labels change 0.0-6.0% (maximum: cosine consistency -20% in PlusRise), AUC changes at most 0.003. None is sensitive.
- Equal weights: 24.0% (positive), 35.3% (negative) and 31.3% (PlusRise) of labels change; positive AUC -0.043 (0.666 to 0.623); the negative AUC is nearly unchanged but
  flags 79% of wrong and 58% of correct annotations at 80 (default 52% and 28%).

## Against the expected outcome (written first)
- "Labels ordered in negative but not positive mode": met.
- "Each cutoff moved by 5 points changes 5-15% of labels": met for glucuronide and PlusRise; up to 23% in some perturbation sets.
- "A 20% weight change alters under 10% of labels": met. "Structure agreement and cosine consistency are the most sensitive": only cosine consistency (up to 6.0%);
  structure agreement changes 1.5-3.4%.

## Limits
Truth is the expected compounds of one reaction library (planar-structure AUC about 0.65); intervals are wide; the perturbation set has no components, so weights
were not tested there; results describe these datasets and are not a calibration.

## Regrading (2026-12-28)
Rerun after the glucuronide reference structures were corrected (see `../glucuronide_dataset/perturbation/report.md`). Numbers above are the
regraded ones; no conclusion changed.
