# MSMLS scoring rules (frozen)
Approved 2026-12-22 15:02 PST, before any library-match results of the new runs were scored.
Jobs: positive 929eae92822847d781055883b6d3b121, negative 57ea95ebe3414196ae1123a65b98414f.

1. App frozen at commit 3160dc3, default weights and thresholds. No tuning.
2. One result per standard per mode; positive and negative reported separately, never pooled.
3. Positive (primary): truth = compound in the file's metadata. Largest feature in that file within 10 ppm of [M+H]+, [M+Na]+, [M+K]+, [M+NH4]+, [M+H-H2O]+, [2M+H]+, or M+ for charged compounds.
4. Negative (secondary): level A and B rows of results_neg_vfinal_no_plate2H.xlsx; main feature matched in the new run within 10 ppm and 0.1 min. The 6 level A rows resting only on a library match are shown separately.
5. Correct = same first InChIKey block as the standard (salts removed). Names do not count.
6. Reported, not counted as errors: no feature, no MS2, no library hit, no library spectrum for the standard.
7. Main result: proportion correct per evidence class, with counts and 95% intervals.
8. Also: app pick vs top-cosine pick (McNemar), AUC of app score and of cosine.
9. Main result uses all libraries; repeated without MSMLS-derived libraries.
10. Old 185-standard benchmark: descriptive comparison only, also on shared standards.
11. Report whatever it shows; stop and discuss if it contradicts the manuscript.

## Amendment, 2026-12-22 15:07 PST, before any scoring
Rule 1 changes at the user's instruction: the app is NextGenWebApps `templates/gnps2_annex.html` at commit 25c9999 (a copy is saved here as app_frozen_25c9999.html), run unchanged in a headless browser with default settings (Orbitrap, 5 ppm; RDKit.js 2026.9.3), workflow "Everything Bagel". It replaces commit 3160dc3 of the old repository.
- Run note: the page's download time limit is raised inside the test browser (large files). It does not enter the score.

## Amendment, 2026-12-22, AFTER the results had been seen (post hoc)
Feature alignment merges co-eluting standards, and the MGF keeps one spectrum from one file. Some standards had been scored on another standard's spectrum.
- A standard is scored only if the searched spectrum (MGF SOURCE_FILE) comes from its own file (positive) or pool (negative).
- A spectrum claimed by two different planar structures from the same file or pool is not scored.
- Excluded standards are reported with those two statuses. Earlier results are kept in summary_before_own_spectrum_rule.json.
