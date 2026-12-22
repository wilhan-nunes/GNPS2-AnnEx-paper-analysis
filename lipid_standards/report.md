# Lipid test on authentic standards (MTBLS1861): results (2026-12-09)

Rules: `protocol.md` (written before any raw data or hit was opened). Assignment: `assignment_*.csv` (by mass only,
checksums in `assignment_checksums.txt`). Per-standard results: `evaluation_per_standard.csv`. Jobs: pos
`ec7bea251c9d4ef6ab854ed342a21d1c`, neg `fcd8d9a72f7f43e389960d5cb1ba0d2b`. Everything Bagel, minimum cosine 0.5, top k 1000;
GNPS-EMBL-MCF removed afterwards; top 10 hits at cosine >= 0.7. App unchanged, Orbitrap 5 ppm.

## Coverage
- 46 of 57 unlabelled standards were assigned to a feature (pos 34, neg 21, both 9). Ambiguous features: 10% (pos), 24% (neg)
  of those matching a standard. Collision energies in the runs: 20 (pos, a few 35-60), 33.33 (neg, a few 30-40).
- Standards with any library hit at cosine >= 0.7: **14 of 34 (41%) in positive mode, 2 of 21 in negative mode.**
- GNPS-LIPID-MAPS-STANDARDS-SPECTRA-DB gave no hit for any assigned feature, so the variant equals the main analysis.
  EMBL-MCF gave 2 rows for assigned features before removal.

## Hits and structures
- Positive hits (105): 78 from PNNL-LIPIDS-POSITIVE, which has no structures; 23% of all hits carry a structure.
- Labels for the 14 positive standards with hits: Structure unknown 8, Inconsistent 3, Consistent 3. Negative: unknown 1,
  inconsistent 1.
- Consistent (3): correct planar structure 3 of 3 (phytosphingosine, tricaproin, C17 sphingosine).
- Inconsistent (3 pos + 1 neg): correct planar structure 2 of 4 (a ceramide with 2 hits; neg PC); the other two had the right
  formula but a different structure.
- Structure unknown (8 pos + 1 neg): top cosine 0.75-0.98 (median 0.95 in positive mode), planar structure not assessable.
- App and top cosine gave the same planar answer in every case (5 correct of 16 with hits; 5 of 55 standards overall).

## Not done
Flagging comparison and class-level accuracy tables: fewer than 15 wrong and 15 correct annotations, so counts only (rule in
`protocol.md`). Formula-level grading of structure-less hits is not possible (library entries have no formula). Class grading
for such hits would depend on name parsing and is not reported.

## Against the expected outcome (written first)
- "Many lipid features return only structure-less entries, labelled structure unknown or inconclusive": met (8 of 14).
- "With LIPID MAPS included the correct standard is present for most": **not met** (no LIPID MAPS hits; 4 of 34 positive
  standards have the correct structure among their hits).
- "Some chain or position isomers among the hits labelled consistent": not observed (0 of 3 consistent were wrong).
- "No advantage for the app over top cosine": consistent (identical planar answers).

## Limits
Only 16 standards with hits; one instrument; identification by mass only; collision energy of the runs may differ from the library
spectra (not tested); not a test of double-bond or sn-position resolution. Hits below cosine 0.7 were not analysed.

## Exploratory: lower cosine thresholds (added after the main results; same jobs and files)
Hits at cosine >= 0.6 or >= 0.5 instead of 0.7 add only 3 standards with a hit (positive 14 -> 17; negative unchanged at 2). See
`evaluation_per_standard_c0.6.csv` and `_c0.5.csv`. The conclusions do not change.
