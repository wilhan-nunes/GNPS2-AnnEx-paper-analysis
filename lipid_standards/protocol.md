# Lipid test on authentic standards (MTBLS1861)

Rules for the user's approval. Written before any raw file was downloaded or searched. Question:
how does the checker behave on lipids, where many isomers and library entries without structures are expected?

## Data
- MetaboLights MTBLS1861 (EMBL-MCF reference library of authentic standards; Q Exactive Plus, C18 reverse phase;
  Avanti, Sigma, Matreya standards; standards mixed as 10-15 non-isobaric compounds).
- Compound list: `lipid_standards_MTBLS1861.csv` (64 lipid entries from the study's identification table; 7 deuterium-
  labelled entries excluded, leaving 57). Checksums in `data_manifest.tsv`.
- Runs: the lipid standard runs in `FILES/` (names `Lipid_*_pos`, `Lipid_Std_mix_*`, `PG_std_*`, `*7PC*`), both
  polarities. Excluded: runs with no MS/MS.
- Tier: test data, not used for tuning. The app and the score are frozen; no change is made after this point.

## Truth (fixed before any search)
- Truth is the injected standard, taken from the study's list, never from the library search or the app.
- A feature with MS/MS in a standard run is assigned to a listed standard if its precursor m/z matches exactly one
  listed standard within 10 ppm as [M+H]+, [M+NH4]+ or [M+Na]+ (positive) or [M-H]-, [M+HCOO]- or [M+CH3COO]-
  (negative). Features matching no standard or more than one are dropped and counted. The list gives no run-to-
  compound mapping and the retention times come from a different method, so assignment is by mass only; this is a
  limitation (an unlisted compound of the same mass would be mislabelled) and is reported as such.
- The assignment file is written and its checksum recorded BEFORE any library search result is opened.
- One feature per standard and mode (largest area), as in the glucuronide analysis.
- Levels graded: lipid class, sum composition (formula), planar structure (first InChIKey block; this separates
  chain and sn-position isomers when the library entry has a structure). MS/MS from these runs cannot resolve
  double-bond position, cis/trans or stereochemistry, so those are not graded. Truth is a mass-matched standard
  without retention-time confirmation, so it is reported as standard-supported, not as MSI level 1.

## Search (needs the user's approval for the upload and the job)
- Everything Bagel library search, same libraries as the glucuronide jobs, minus `GNPS-EMBL-MCF` (source of
  the standards; leakage), minimum cosine 0.5, 4 peaks, tolerances 0.01 Da, top k 1000; then the top 10 hits at
  cosine >= 0.7 (as in the glucuronide analysis).
- Main analysis: all libraries except EMBL-MCF. Variant: also without `GNPS-LIPID-MAPS-STANDARDS-SPECTRA-DB`
  (it may contain spectra of the same Avanti standards), obtained by filtering the same result, then top 10.
- Scoring: web application as it is, Orbitrap tolerance 5 ppm, default weights and cutoffs.

## Descriptive step before scoring
Per library: number of hits and share with a structure (SMILES or InChIKey), for the main analysis and the variant.

## Measures
- Per level (class, formula, planar structure): correct for the app and for top cosine, of all standards and of
  those with a hit; spectra with no hit; whether the correct standard appears among the hits.
- Labels: counts of consistent, inconclusive, inconsistent and structure unknown by class; correct share within
  each label; wrong annotations labelled consistent.
- Flagging (AUC for the app score, cosine of the selected structure, cosine gap, paired bootstrap 95% intervals
  over standards, 2,000 resamples) only if there are at least 15 wrong and 15 correct annotations; otherwise
  counts only, no comparison.
- Rule: "the app does better" only where the paired interval of (app - cosine) lies above zero.

## Expected outcome (written before running)
No advantage for the app over top cosine. Many lipid features will return only entries without a structure, so
the checker will report "Structure unknown" or inconclusive for them; with LIPID MAPS included, the correct
standard will be present for most and accuracy at the class and formula level will be high, while chain and
position isomers among the hits will sometimes be labelled consistent. Whatever the result, it is reported.

## Stop and ask
Assignment ambiguous for more than 30% of the features that match a listed standard (wording corrected on 2026-12-09 with the user's approval; the first wording counted all features, 95% of which match no standard); any standard-run MS/MS found to come from a library
listed above; files larger than expected; any wish to change a library list or rule after results are seen.

## Approval gates
Ask the user before: downloading raw files (sizes first), uploading anything to GNPS2, submitting jobs.

## Limits
About 57 standards, mostly common lipids from non-isobaric mixtures; one instrument and laboratory; identification
by mass only; no test of double-bond position or stereochemistry. Not a test of lipid isomer resolution in general.

## Log
- 2026-12-09: jobs finished (pos `ec7bea251c9d4ef6ab854ed342a21d1c`, neg `fcd8d9a72f7f43e389960d5cb1ba0d2b`). Assignment by mass written and
  checksummed (`assignment_checksums.txt`) before any library result was opened: 34 (pos) and 21 (neg) standards assigned,
  46 of 57 in at least one mode; ambiguous 10% (pos) and 24% (neg) of features matching a standard. User approved proceeding.
- 2026-12-09: library hits downloaded (checksums in `hits_summary.txt` is derived; raw checksums: pos 33ec6ddc..., neg fd122b1d...). LIPID MAPS
  contributed no hit for any assigned feature, so the variant without it equals the main analysis. Flagging comparisons not done
  (fewer than 15 wrong and 15 correct annotations). Results: `report.md`.
