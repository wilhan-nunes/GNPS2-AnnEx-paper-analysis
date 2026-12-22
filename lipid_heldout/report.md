# Held-out lipid test: results (2026-12-09)

Rules: `protocol.md` (written before any query was selected). Job `65c9d1f6b9c849fe91c5acf9ea05fd32` (Everything Bagel library search, 330 queries, minimum
cosine 0.5, top k 1000; precursor masses match `queries.tsv` for all 327 queries with hits; none reached the cap). Per query: `evaluation_per_query.csv`.
Code: `select_queries.py`, `evaluate.py`, `summarize.py`. App unchanged.

## Present condition (query's source family and near-duplicates removed)
- 139 of 330 queries (42%) have any hit at cosine >= 0.7; 36% of their hits carry a structure (601 of 969 hits come from PNNL-LIPIDS, none with a structure).
- Class right for 93% of queries with a hit (app = top cosine). Planar structure for the 105 chain-resolved queries: app 3, top cosine 2; the correct
  structure appears among the hits for only 4 of 105. Formula is right for 66 of 72 answers that have a structure; answers without structure carry no formula.
- Labels of the 139: structure unknown 64, inconsistent 27, inconclusive 25, consistent 23. Glycerophospholipids and glycerides get structure unknown for
  the large majority; the 23 consistent ones are fatty acids, acylcarnitines and sphingolipids, all with the right class and formula.
- Hit rate by class: acylcarnitines 7/11, glycerides 33/64, glycerophospholipids 50/111, fatty acids 40/120, sphingolipids 9/24.

## Absent condition (also without any entry of the query's planar structure)
- 121 queries have a hit; labels: structure unknown 79, inconsistent 18, inconclusive 13, consistent 11. Class right 88%, planar structure right 0 (by construction).
- Of the 39 wrong answers that carry a structure: inconsistent 15, inconclusive 13, **consistent 11 (28%)**; the consistent ones are fatty acids (9 of 31) and
  acylcarnitines (2 of 5), none are glycerophospholipids. Counting the structure-unknown answers as well, 11 of 121 (9%) are labelled consistent.

## Not possible
Flagging comparison (AUC against cosine and the cosine gap): only 2 wrong and 3 correct chain-resolved annotations with structures, far below the
15 and 15 required by the rules; counts only. Class by class results likewise.

## Cross-check of my classes with the GNPS2 class columns (each query's own library entry, 323 of 330 classified)
Glycerides 64 of 64 are Glycerolipids; glycerophospholipids 97 of 111 are Glycerophospholipids (11 are sphingomyelins, which NPClassifier calls
Sphingolipids; my substructure rule groups them with the phosphate lipids); sphingolipids 20 of 24; acylcarnitines 11 of 11 (Fatty esters). My
"fatty acid" class is loose: about half are Fatty Acids and Conjugates, the rest fatty amides, polyketides, peptides and others.

## Against the expected outcome (written first)
- "Planar accuracy is high for glycerophospholipids with chain-resolved entries": **not met** (3 of 105 correct overall).
- "At least a quarter of the wrong planar answers in the absent condition are labelled consistent": met among answers with a structure (28%), not among all
  answers with a hit (9%).
- "Many hits without structures give structure unknown": met (64 of 139 present, 79 of 121 absent).
- "The app flags better than cosine alone": could not be tested.

## Limits
Truth is a library annotation; chain-resolved names for 105 queries only; positive mode; several instruments and collision energies; lipid classes by
substructure rules (cross-check above); chain-level lipids are rarely present with structures in more than one library, so the test has almost no
correct answers to compare with. Hits below cosine 0.7 were not analysed.
