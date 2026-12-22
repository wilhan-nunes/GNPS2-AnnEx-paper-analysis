# Failure catalogue: wrong structure classed "Consistent evidence" (primary set)

11 cases from 7 compounds. All wrong structures share the true formula. Mirror plots: `mirror_plots/`.
All wrong cases (26, from 21 compounds) with score components: `results/failures.tsv`.

| Query | Truth | Called | In unchanged run too? | Spectral evidence (entropy similarity, wrong / correct) | Libraries supporting |
|---|---|---|---|---|---|
| 7 | chlorogenic acid | cryptochlorogenic acid | no (removed only) | 0.91 / 0.91, not separated | 2 |
| 46 | tauroursodeoxycholic acid | taurodeoxycholic acid | no | 0.92 / 0.92, not separated | 3 |
| 33 | nootkatone | alpha-cyperone | yes | 0.93 / 0.93, not separated | 1 |
| 13 | sulfafurazole | sulfamoxole | yes | 0.88 / 0.96, correct clearly closer | 1 |
| 49 | 4-aminophenol | 2-aminophenol | yes | 0.85 / 0.92, correct clearly closer | 2 |
| 15 | aesculin | daphnin | no | 0.61 / 0.87, correct closer (removed by design) | 1 |
| 20 | homovanillic acid | 2,6-dimethoxybenzoic acid | yes | 0.80 / correct not retrieved | 3 |

Truth is the source library's label; none has been confirmed with retention time. "Not separated" means these
library spectra do not distinguish the two, not that MS/MS never could.

## Component points (mean)
| Component (maximum) | Correct and consistent (25) | Wrong and consistent (11) | Other wrong (15) |
|---|---|---|---|
| Structure agreement (40) | 36.2 | 35.3 | 22.7 |
| Cosine consistency (20) | 19.2 | 19.1 | 16.7 |
| Max cosine (15) | 14.3 | 13.0 | 12.7 |
| Tanimoto (15) | 13.6 | 13.4 | 9.7 |
| Shared peaks (5) | 2.9 | 2.0 | 2.2 |
| Library diversity (5) | 3.2 | 2.0 | 1.5 |

## Hypotheses (not tested)
| id | Mechanism | Predicted effect |
|---|---|---|
| H1 | Most weight measures agreement among hits; hits can agree on a wrong isomer | Raising weights among agreement terms will not separate these cases |
| H2 | Query-to-spectrum fit is underweighted (max cosine 15 points) and hit counts can outvote a closer structure | Choosing or capping by the margin in spectral similarity would flag cases 13 and 49 |
| H3 | Some isomers are not separated by the available spectra | Reporting "isomers not resolved" when another retrieved same-formula structure is about as similar would flag case 33 (unchanged) |
| H4 | Support from a single library is less independent | Requiring two or more libraries for "consistent" would flag 13, 15, 33, at some cost in correct answers |

H3 cannot act when only one isomer is retrieved: cases 7 and 46 fail only when the correct compound is removed, and case 20 never retrieves it.
