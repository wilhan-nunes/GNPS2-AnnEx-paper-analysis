# Positive mode without the multiplex synthesis library

Approved by the user; written on 2026-12-08 while the job was still running.

## Question
How much of the positive-mode result depends on `LIBRARY-MULTIPLEX-SYNTHESIS`?

## Jobs
- With: `d34979ef785140178bed1a68109fb9d8` (original; workflow 2026.11.16).
- Without: `2d1187fc6d674d6481d1bb74f985e95d` (LC/LIBRARY only; workflow 2026.12.03). Inputs, tolerances, minimum
  cosine 0.7, 4 peaks and top 10 are the same.

## Method
Same truth, grading and measures as `../scripts/evaluate.py`: one feature per compound (largest area), correct
formula and planar structure for the app and top cosine, flagging AUC for the app score, cosine and cosine gap with
bootstrap intervals over compounds. Report (a) each job on its own evaluated set and (b) the compounds evaluated in
both. A compound with no library hit counts as not annotated. Check first whether the two jobs produced the same
features.

## Expected outcome
Planar-structure accuracy falls noticeably from 79%; fewer compounds get a hit. No clear prediction for flagging.
The result is reported whatever it is. No change to the score. This does not test where the synthesis spectra came from.
