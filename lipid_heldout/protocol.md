# Held-out lipid test (library spectra held out by source)

Rules for the user's approval. Written before any query is selected or searched. Question: does the
checker handle lipids, where many isomers and chain-composition neighbours exist, and does it flag wrong or over-specific
structures? Complements the authentic-standard test in `../lipid_standards/` (57 standards, few with hits).

## Truth (tier 3: library spectra held out by source)
- The truth for a query is the structure annotation of the query's own library entry. It is never taken from the search or
  the app. Weaker than an authentic standard: library annotations can be wrong, and some lipid entries assign chains that
  were only presumed. Stated as a limitation.
- Levels: class, formula (sum composition), planar structure (first InChIKey block). The planar level is graded only for
  queries whose name states the chains explicitly (for example `PC(16:0/18:1)` or `PC 16:0_18:1`); entries with a sum
  composition only (for example `PC 34:1`) are graded at class and formula. MS/MS from these libraries does not resolve
  double-bond position, cis/trans or stereochemistry, so these are not graded.

## Queries
- Local positive-mode copies of GNPS libraries (checksums in `../perturbation_pilot/results/library_checksums.txt`).
  Candidate counts (headers only; `candidate_counts.txt`): MassBank 2,675 lipid spectra, MoNA 2,678, GNPS-NIST14-MATCHES 730,
  GNPS-LIBRARY 260, GNPS-IOBA-NHC 153, BERKELEY-LAB 76, others fewer; mostly glycerophospholipids and fatty acids.
- Sources: MassBank and MoNA (one source family, since MoNA contains MassBank records), GNPS-NIST14-MATCHES, GNPS-LIBRARY,
  GNPS-IOBA-NHC, BERKELEY-LAB. Not used as sources: propagated or MassQL-derived libraries (GNPS-N-ACYL-LIPIDS-MASSQL),
  PNNL-LIPIDS (no structures), libraries with fewer than 50 lipid compounds.
- Selection: positive mode, structure present, at least 6 fragment peaks, lipid class by the substructure rules of
  `count_candidates.py` (fatty acid, glycerophospholipid, glyceride, sphingolipid, acylcarnitine). One spectrum per planar structure
  and source family (random, seed 20261209). At most 40 compounds per source family and class, at most 400 in total.
- Excluded: compounds used in the pilot (development tier: `../perturbation_pilot/data/lipid_candidates.mgf` and its queries).
  No tuning of any kind; one run.

## Conditions (one search, two filters)
- Present: all libraries except the query's source family, and except near-duplicates of the query (same planar structure and
  cosine >= 0.99 with the query).
- Absent: as present, and additionally without any entry with the query's planar structure, so only neighbours remain
  (the correct compound is removed).

## Search (needs the user's approval for the upload, the job and the downloads)
- Query spectra are public library spectra; nothing private is uploaded. GNPS2 library search, all libraries of the
  glucuronide jobs (88 files), minimum cosine 0.5, 4 matched peaks, tolerances 0.01 Da, precursor and window filters on, top k 1000;
  then the top 10 hits at cosine >= 0.7 after the filters above (as in the other analyses). Spectra reaching the cap are counted.
- Scoring: the web application as it is (default weights, cutoffs, Orbitrap 5 ppm), with the query MGF supplied for peak counts.

## Measures
- Present: accuracy at each level for the app and for top cosine (of all queries and of those with a hit); queries with no hit;
  share of hits and of queries lacking structures, by library; labels by class; correct share within each label; wrong
  annotations labelled consistent; calibration by class.
- Absent: share of wrong planar answers by label (consistent, inconclusive, inconsistent, structure unknown); share with the right
  class and formula.
- Flagging: wrong planar annotations of the absent condition against correct annotations of the present condition (as in the
  perturbation test), AUC for the app score, the cosine of the selected structure and the cosine gap; paired bootstrap 95%
  intervals over compounds (2,000 resamples), plus results by lipid class. Rule: "the app does better" only where the paired
  interval of (app - cosine) lies above zero.

## Expected outcome (written before running)
Planar accuracy is high for glycerophospholipids with chain-resolved entries, and the app does not beat top cosine at
choosing. In the absent condition at least a quarter of the wrong planar answers are labelled "Consistent evidence", because
hits agree on class and formula. The app flags better than cosine alone, as in the glucuronide set, but not clearly better
than the cosine gap except in the absent condition. Many hits from PNNL or other libraries without structures give
"Structure unknown". The result is reported whatever it is.

## Stop and ask
Fewer than 150 compounds after the selection; a source family contributing more than half of the queries; more than 20% of
queries reaching the cap; any wish to change a rule, a library list or the score after results are seen.

## Limits
Library annotations as truth; chain-level truth only for chain-resolved names; positive mode only; spectra from several
instruments and collision energies; neighbours in the libraries limit the isomer test; not a test of double-bond position.

## Log
- 2026-12-09, before any search: the candidate counts above came from header counts that also included negative-mode spectra
  (the local MoNA and MassBank files contain both polarities). Selection therefore applies positive mode, charge 1, and an adduct check
  from the precursor mass ([M+H]+, [M+NH4]+ or [M+Na]+ within 15 ppm of the structure). Selection (seed 20261209):
  268 queries, 241 unique planar structures, 98 with chain-resolved names; families GNPS-LIBRARY 83, NIST14-MATCHES 74,
  MassBank+MoNA 59, IOBA-NHC 52 (largest share 31%). Stop conditions on size and family share not triggered. Checksums in
  `selection_summary.txt`. The lipid substructure rule needs a saturated stretch of eight CH2 groups, which excludes lipids whose chains are
  all polyunsaturated; stated as a limitation.
- 2026-12-09 (still before any search; the user had not uploaded the first file): the lipid definition was changed from "eight saturated CH2 in a row"
  to "longest chain of non-ring carbons of at least 12 atoms, any bond order", plus the same class substructures, so that polyunsaturated
  lipids are included. The library files carry no class fields, so classes still come from these substructures; the ClassyFire and NPClassifier
  columns of the GNPS2 results will be used afterwards to cross-check them. Selection rebuilt with the same seed: 330 queries, 296 unique
  planar structures, 105 chain-resolved names; families GNPS-LIBRARY 88, NIST14-MATCHES 100, MassBank+MoNA 78, IOBA-NHC 64 (largest share 30%).
  Checksums in `selection_summary.txt`. The first version (268 queries) is kept as `queries_first_version.tsv` and was not searched.
- 2026-12-09: results in `report.md`. Flagging comparison not done (2 wrong, 3 correct; fewer than 15 each). The class cross-check with the GNPS2 class
  columns was done (own library entries, 323 of 330 classified).
