# Run 1: failure analysis and baseline comparison

Development data only (pilot compounds). Truth: library labels held out by source (tier 3).
Local search engine, not GNPS2. Positive mode.

## Cases
Primary set: 70 unchanged spectra plus 70 "correct compound removed" cases. Checker: 44 correct, 26 wrong,
38 without a structure, 32 with no hit. Unchanged only: 44 correct, 5 wrong.

## Baselines (design B: all methods judge the checker's annotation; 95% intervals, bootstrap by compound)
| Method | AUC | Wrong flagged at 10% false flags | at 20% | AUC, checker minus method |
|---|---|---|---|---|
| Checker | 0.70 [0.59, 0.82] | 0.12 [0.00, 0.52] | 0.42 [0.12, 0.75] | |
| Cosine | 0.85 [0.71, 0.95] | 0.73 [0.32, 0.91] | 0.81 [0.55, 0.96] | -0.15 [-0.31, +0.04] |
| Cosine + peaks | 0.76 [0.66, 0.84] | 0.27 [0.12, 0.55] | 0.42 [0.22, 0.69] | -0.06 [-0.20, +0.09] |
| Entropy similarity | 0.75 [0.63, 0.86] | 0.39 [0.12, 0.66] | 0.54 [0.27, 0.83] | -0.05 [-0.18, +0.09] |
| Top-two gap | 0.67 [0.57, 0.78] | 0.42 [0.21, 0.63] | 0.50 [0.32, 0.71] | +0.03 [-0.11, +0.18] |
| Top-10 agreement | 0.65 [0.55, 0.76] | 0.28 [0.11, 0.54] | 0.48 [0.21, 0.69] | +0.05 [-0.09, +0.19] |

Pre-set reading: the checker is **not distinguished** from any baseline. Unchanged spectra only (5 wrong):
checker 0.57, baselines 0.61-0.77, all intervals wide. Without the lipid arm (added afterwards): checker 0.77,
cosine 0.85. Stress variants (descriptive; include mass shifts): checker 0.55, below entropy similarity and
cosine + peaks with intervals excluding zero when judging the checker's annotation.

Cosine's lead in the primary set is partly built in: removing the correct compound leaves weaker matches.

## Calibration (share correct)
| Class | Unchanged | Primary set |
|---|---|---|
| Consistent | 25/29, 0.86 [0.72, 0.97] | 25/36, 0.69 [0.53, 0.87] |
| Inconclusive | 14/14, 1.00 | 14/24, 0.58 [0.40, 0.76] |
| Inconsistent | 5/6, 0.83 [0.50, 1.00] | 5/10, 0.50 [0.20, 0.80] |

On unchanged spectra "consistent" was not more often correct than the other classes.

## Subgroups (primary set; see results/subgroups.tsv)
With support from one library (17 wrong, 12 correct) the checker AUC was 0.47, cosine 0.81. With three or more
libraries (5 wrong, 19 correct): checker 0.84, cosine 0.68. Small groups; exploratory.

## Claims
| Claim | Status | Basis |
|---|---|---|
| The checker flags wrong annotations better than simple rules | **Not supported** here | Table above |
| Isomer ambiguity is flagged | **Not supported** as a general claim | 7 compounds with a wrong isomer classed consistent |
| Consistent class is more often correct | **Not supported** on unchanged spectra; weak trend with removed cases | Calibration |
| Hits lacking structures leave annotations unassessable | Supported | 15 of 20 lipid queries |
| Lipid sn-position or double-bond ambiguity is flagged at the right level | Untested | Too few assessable lipids |
| Benefit on authentic standards with RT | Untested | No tier 1 data |
| Negative mode, other instruments or collision energies, adducts, in-source fragments | Untested | Not in data |
| Realistic chimeras, noise and decoys | Untested | Pilot design flaws |
| Comparison with in silico tools (SIRIUS, MS2Query) | Untested | Not run |

## Limitations
- Not blind to the pilot's point estimates; 5 wrong cases on unchanged spectra.
- Truth from library labels, which can be wrong; no retention time.
- Library query spectra are cleaner than sample features; selection required the compound in a target library.
- The local engine differs from GNPS2 (same class for 171/185 standards).
- Simple baselines have many tied values (for example, no competing structure), which limits their curves.
- Many comparisons without correction.
- Removed-compound cases are all wrong by construction and share compounds with the unchanged cases.
- Library licences and cross-library re-uploads of the same raw data were not audited beyond the peak check.

## Reproduce
`python -I -B rescore.py --app-repo <NextGenWebApps>` then `python -I -B analyze.py`.
Checksums: data_manifest.tsv; versions: environment.txt; compounds to exclude later: development_compounds.tsv.
