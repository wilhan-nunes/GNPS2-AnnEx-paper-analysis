# Decoy spectra test (positive mode, glucuronide set)

Rules for the user's approval. Written before any decoy is built or searched.
Question: when the query spectrum does not belong to any compound in the libraries, how often does the checker still label the
best hit "Consistent evidence", and does it flag these hits better than cosine alone? This is not a target-decoy FDR estimate
(the checker does not set a search cutoff); it uses decoys as spectra that are wrong by construction.

## Method reference
Scheubert et al., Nat. Commun. 8, 1494 (2017), doi:10.1038/s41467-017-01318-5, "spectrum-based" decoy method (Fig. 1c).
Where the paper is silent (intensity assignment) the choice below is mine and is stated as such.

## Queries and decoy pool
- Source spectra: the 468 unperturbed (control) positive-mode spectra of the glucuronide set
  (`../perturbation/glucuronide_perturbed_pos.mgf`, variant = control). Truth for a source = its known compound (never taken
  from the tool).
- Pool: all positive-mode spectra of the local library copies (`../../perturbation_pilot/data/libraries`, checksums in
  `../../perturbation_pilot/results/library_checksums.txt`). No download needed.
- Negative mode is not run (it would need a negative-mode library download; asked separately if wanted).

## Decoy construction (one decoy per source spectrum per replicate; 10 replicates, seeds 20261211 + 0..9)
1. Target ion count = number of peaks of the source spectrum. The decoy precursor m/z equals the source precursor m/z (so the
   precursor filter behaves as for a real query).
2. Start from the precursor ion (if the source has one).
3. For each ion added to the decoy, take all pool spectra that contain that ion within 5 ppm; draw five ions uniformly from
   these spectra into a candidate set (all, if fewer than five). Draw one ion from the candidate set into the decoy. Repeat
   until the target ion count is reached or the candidate set is empty (then restart from a random pool ion; counted).
4. Discard ions within 5 ppm of an ion already in the decoy, and ions above the precursor mass.
5. Intensities: the source spectrum's own intensities, assigned to the decoy ions in random order (my interpretation; the paper
   says only that the intensities of the original ions are used).
6. Checks before searching (reported): no decoy shares more than 50% of its ions (5 ppm) with its source or with any single pool
   spectrum with the same precursor (+/- 0.01 Da); decoys that fail are rebuilt with the next seed offset, not searched as they are.

## Search (needs the user's approval: upload of the decoy MGF, job submission, downloads)
- Decoy spectra are synthetic; nothing private is uploaded. One MGF, 4,680 decoys (468 x 10), scans numbered by replicate.
- GNPS2 Everything Bagel, same libraries and parameters as the positive threshold job `12b61864b00c4915bea3db6734d9a905`
  (minimum cosine 0.5, top-k 1000), then filtered offline to hits at cosine >= 0.5, 0.6 and 0.7 and the top 10 (equal to a rerun,
  as shown for the synthesis-library test).
- Scoring: the web application as it is (default weights and cutoffs, Orbitrap 5 ppm); no query MGF peak counts for
  decoys beyond what the app reads from the supplied decoy MGF.

## Measures (per cosine threshold, averaged over replicates, intervals by bootstrap over source compounds, 2,000 resamples)
- Decoys with at least one hit; hits per decoy.
- Label of the top hit: consistent / inconclusive / inconsistent / structure unknown; share labelled Consistent.
- A hit whose planar structure equals the source compound is reported separately and excluded from "wrong".
- Comparison: the same shares for real wrong answers of the control condition (positive: 59 wrong of 208 with a hit at 0.7).
- Flagging: AUC for separating decoy hits (wrong) from correct control answers, for the app score, the cosine of the selected
  structure and the cosine gap. Rule: "the app does better" only where the paired interval of (app - cosine) lies above zero.

## Expected outcome (written before running)
At cosine 0.7 fewer than 5% of decoys get a hit (the pilot had 1 of 50 non-lipid decoys); at 0.5 more do. Decoy hits are mostly
single hits or disagreeing hits with low cosine, so the large majority are labelled Inconsistent or Inconclusive and under 5%
Consistent, lower than the share among real wrong answers. The app flags decoys about as well as cosine alone. This is an easy
negative class (low cosine), so it will overstate flagging for realistic wrong answers; the removed-compound test remains the
main evidence.

## Stop and ask
Fewer than 100 decoys with a hit at cosine 0.5 over all replicates (then only counts are reported); more than 10% of decoys
failing the similarity check; any wish to change a rule, the pool or the score after results are seen.

## Limits
Positive mode only; random ions drawn from library spectra are not a model of real chemistry; the paper found this decoy type
less accurate for FDR than fragmentation-tree decoys on unfiltered libraries, so no FDR is claimed; decoys keep the source
precursor mass, which favours hits to isomers and neighbours of the source compound.

## Log
- 2026-12-11, before any search: pool = 546,241 positive-mode library spectra (47.4 M peaks; IONMODE=Positive; 18 local library files).
  4,680 decoys built (468 sources x 10 replicates, `build_decoys.py`, seeds 20261211+replicate), none failing the similarity check
  (largest overlap with the source 0.18, with a same-precursor pool spectrum 0.44; limit 0.5), ion counts equal to the sources.
  MGF md5 8d8ca4ebeb3a4aece756abd389d7f3cf. Files: `decoys_pos.mgf`, `decoy_map.tsv`.
- 2026-12-11, search done: EB job `0c9fa0c2c7b941068ccfeeb8566b3d36` (DONE, 14 min; parameters as in the protocol). Result file
  `merged_library_search_results.tsv` holds the header only: 0 hits for the 4,680 decoys at cosine >= 0.5 and >= 4 matched peaks
  (raw result sha256 d5b0994d...b7c378). Deviation: the job used 89 library files, one more than the threshold job (88):
  MULTIPLEX-SYNTHESIS-LIBRARY-ALL-PARTITION-7.mgf. The stop rule (fewer than 100 decoys with a hit) is triggered: only counts are
  reported and no label analysis is run. Not verifiable from the server: that the uploaded file is byte-identical to `decoys_pos.mgf`
  (md5 8d8ca4eb...); the job lists the input file name but not its size or number of spectra.

## Local cosine check (DRAFT for approval; added 2026-12-11 after the zero-hit result; not yet run on data)
Purpose: check that "no hits" is credible and not an upload or format failure. Reads only; no new search.
- Library side: the 18 local positive-mode library copies (not the 89 files of the job), spectra within 0.01 Da of the query precursor.
- Cosine: greedy one-to-one matching within 0.01 Da, square-root intensities, unit norm; hit = cosine >= 0.5 and >= 4 matched peaks.
  This approximates the GNPS2 search (no window or precursor-region filtering), so it is calibrated first.
- Calibration (positive control): the 468 unperturbed source spectra against the same local library, compared with the best cosine
  of the same spectra in the existing Everything Bagel search (`../data/task/perturbed_pos_top10.tsv`). Trust the check only if the
  correlation is at least 0.95 and the local value is within 0.05 of the EB value for at least 90% of queries; otherwise report the
  mismatch and stop.
- Then: best local cosine for each of the 4,680 decoys; report the number at >= 0.3, 0.4, 0.5, 0.6, 0.7 and the maximum.
- Reading: if the local count at 0.5 is also (near) zero, the GNPS2 result is consistent with the decoys. If the local check finds many
  decoys at >= 0.5, the upload or the job is suspect and the search is to be repeated. Nothing is tuned.
- Limit: 18 of 89 library files, and an approximate cosine, so it can only support, not replace, the GNPS2 search.
- 2026-12-11, local cosine check run (rules above). Calibration FAILED the pre-set criteria: over the 468 control queries correlation
  0.073 and 53.6% within 0.05 of the EB cosine; restricted afterwards to the 252 queries whose best EB hit comes from one of the 18 local
  libraries (a diagnostic, not a changed rule) correlation 0.281 and 79.4% within 0.05. Per the rule, the check is not trusted and is
  reported as a mismatch. Its decoy counts are therefore not evidence either way: local cosine >= 0.5 for 13 of 4,680 decoys
  (>= 0.7 for 2; maximum 0.738), where the GNPS2 job returned 0. The local search does not replicate the GNPS2 workflow, as the user
  warned. Files: `local_cosine.log`, `local_cosine_calibration.csv`, `local_cosine_decoys.csv`.
- 2026-12-11, upload verified: the input file of job `0c9fa0c2...` (`input_spectra/decoys_pos.mgf`, downloaded from the job) is
  byte-identical to the local `decoys_pos.mgf` (4,176,764 bytes, md5 8d8ca4eb...). The zero-hit result is not an upload error.
