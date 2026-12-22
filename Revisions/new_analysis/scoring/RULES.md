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
