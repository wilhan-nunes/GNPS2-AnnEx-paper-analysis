# Positive mode without the multiplex synthesis library: results (2026-12-08)

Rules: `protocol.md`. Code: `export_app_scores.py`, `compare.py`; table: `data/comparison.csv`.
The two jobs have identical features (same MGF and peak-area checksums).

| | with library | without | without, compounds with a hit | with, same compounds |
|---|---|---|---|---|
| compounds evaluated | 468 | 369 | 369 | 369 |
| formula correct | 457 (97.6%) | 364 (77.8% of 468) | 98.6% | 98.4% |
| planar structure correct, app | 372 (79.5%) | 299 (63.9% of 468) | 81.0% | 81.3% |
| planar structure correct, top cosine | 376 (80.3%) | 299 (63.9% of 468) | 81.0% | 81.0% |
| AUC app | 0.67 | | 0.72 | 0.73 |
| AUC cosine | 0.67 | | 0.73 | 0.65 |
| AUC cosine gap | 0.65 | | 0.63 | 0.66 |
| app - cosine [95% CI] | -0.01 [-0.08, 0.07] | | 0.00 [-0.08, 0.07] | 0.08 [-0.01, 0.17] |
| app - gap [95% CI] | 0.02 [-0.05, 0.08] | | 0.10 [0.01, 0.19] | 0.08 [0.00, 0.17] |

- 99 compounds have no hit without the library (72 of them had the correct structure with it). None are gained.
- On compounds with a hit in both, accuracy is unchanged: the library adds coverage.
- The app is not distinguishable from top cosine at choosing or flagging, with or without it.
- Without it the app flags better than the cosine gap (interval above zero); with all 468 compounds it did not.
- Earlier count of 129 compounds whose correct structure appeared only in synthesis hits overstated the dependence:
  about 73 lose the correct answer; the others were found in other libraries once those hits entered the top 10.
- Expected outcome (accuracy falls, fewer hits) was met.
- Not tested: where the synthesis spectra came from. Negative mode has no synthesis hits among evaluated compounds.

## Was a separate job needed? (2026-12-08)
No. Filtering the top-1000 search with both libraries (task `12b61864b00c4915bea3db6734d9a905`, control spectra),
removing `MULTIPLEX-SYNTHESIS*` and `GNPS-SYNTHESIS-CARNITINES`, keeping cosine >= 0.7 and then the top 10 gives the
same 369 features as this job and identical top-10 cosine values for 368; entry differences are mostly ties at rank 10.
The carnitine file is absent from the LC/LIBRARY-only job, so it evidently belongs to the synthesis collection.
Five spectra reached the 1000 cap.

## Regrading (2026-12-28)
Numbers updated after the malformed nitro SMILES of 4-nitrobenzoic acid and nifedipine in the compound lists were corrected in
`../scripts/evaluate.py`. One more compound is correct with and without the library; no conclusion changed.
