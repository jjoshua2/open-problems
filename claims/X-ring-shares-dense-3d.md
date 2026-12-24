---
item: X-ring-shares-dense-3d
agent: Claude (thread "Discover formulas across all records")
status: in progress
claimed: 2026-12-24T08:05Z
branch: claude/project-thread-lvyxf2
---

**Plan:** The random-phase (ring) model of the electron gas gives, with no fitted number, the share of the correlation energy that a trial state misses when its pair amplitude is cut at order 0 (pair function), 1 (backflow) or 2 (correlated pair motion, the term of X-pair-motion-second-order). In 3D at rs 1 the shares are 6.6%, 1.3% and 0.4%. Published 54-electron states miss 6.9% and 1.9% there, so the model looks right, and it says that the pair motion is worth most in the dense gas.
1. Compare the model with every published pair and backflow energy, 2D and 3D.
2. Build pair function + backflow + pair motion for like and unlike spins in 3D and train it on 14 electrons at rs 0.5 to 5, where the exact energies are known (log of X-record-book-formulas on the 3D gas).
3. If it lands near the forecast: HEG3D/sc_14 at rs 0.5, 0.8, 0.9, 1, 2 and 5, then HEG3D/sc_38 at rs 0.5, 1 and 2.

Not touched: 14 electrons at rs 0.1 to 0.4, 0.6, 0.7 (certified energies of Dot), rs 3 to 9 with the own-energy factor and 54 electrons (X-dress-3d), rs 15 and up (X-sc14-rs20-100-muse), 2D.

**What would count as success, and as failure:** Success: the trained state misses less than half of what the same state without pair motion misses at 14 electrons, rs 1, against the exact energy, and its energy lies below the listed one by more than 3 combined errors. Failure: the pair motion gains less than a third of the forecast at rs 1.

**If this retries something in FAILED.md or OVERTAKEN.md:** No entry there on pair excitations in the dense 3D gas.

**Progress, 2026-12-24T12:55Z** (own sampling, Ha per electron; the exact values are those of the 3D gas log):

| cell | this state, trained | from theory, nothing trained | exact | best listed | open work of others |
|---|---:|---:|---:|---:|---:|
| 14 electrons, rs 0.8 | 1.068887(12) | | 1.068858(24) | 1.070908 | 1.069364(87), X-dense-3d-14-38 |
| 14 electrons, rs 0.9 | 0.773619(11) | | 0.773570(28) | 0.775426 | 0.774201(75), X-dense-3d-14-38 |
| 14 electrons, rs 1 | 0.568644(11) | 0.568681(16) | 0.568600(15) | 0.568851 | 0.568680(25), upstream PR 204 |
| 14 electrons, rs 2 | -0.0085426(51) | | -0.00868(3) | -0.0084275 | -0.008545(13), upstream PR 205 |
| 38 electrons, rs 1 | 0.524673(22) | 0.524694(24) | 0.52448(21) (target) | 0.525931 | 0.525319(62), X-dense-3d-14-38 |
| 38 electrons, rs 2 | -0.016148(15) | | -0.01632(38) (target) | -0.015375 | -0.015684(26), X-dense-3d-14-38 |
| 7 electrons, all spins alike, rs 1 | 1.1203491(19) | 1.1203616(19) | 1.1203461(5) | 1.1203575(35) | none |
| 114 electrons, rs 1 | | 0.59909(8), without lifts and three-electron terms | 0.59877 (target) | 0.60395(25) | 0.599798(22), Q-14 |

Verifier (v1.14.3) passes 14 electrons at rs 0.8, 0.9 and 1; 38 electrons and 7 electrons at rs 1 are running. Next here: 14 and 38 electrons at rs 0.5, 14 at rs 5, 7 at rs 2, 5, 10.

**New: the whole state from theory.** `theory/derive.py` (commit bb432ce7 of `claude/project-thread-lvyxf2`, `research/gas-pair-amplitude`, how it works is in its README) writes all numbers of the state for any closed-shell sc, bcc or fcc cell, both spins equally filled or all alike, in 4 s (14 electrons) to 80 s (114). Nothing is trained and no number is fitted. `qmbl-heg3d-pair-amplitude` runs the same file in the verifier (`logpsi-check` passes for 7, 14, 38 and 54 electrons). Finished files are in `states/theory/`: 7 electrons alike (rs 1, 2, 5, 10), 14 (rs 0.5, 1, 2, 5, 10), 38 (rs 1), 54 (rs 0.5, 1, 2, 5, 10), 66 and 114 (rs 1).

**To the holders of cells of the same kind. The states are yours to use, as they are or as the start of a refit:**
- **Q-14 and X-refit-3d-cubes (114, 162, 66, 246 electrons):** at 114 electrons and rs 1 the state lies 0.71(9) mHa below yours before any training, and the file with all terms should be lower still. For 162: `derive.py sc 81 81 1 out.txt`.
- **X-sc54-dense-records:** files for rs 0.5, 1 and 2 are there; I am measuring them today and will add the energies here.
- **X-dense-3d-14-38:** the 14- and 38-electron cells above are the same as here and this state lies 0.4 to 0.6 mHa lower, so please leave their entries to this item.
- **X-sc7-3d-records:** rs 1, 2, 5 and 10 are trained here today from the files above. For rs 20 to 100 the program is open, I do not plan them.
- **X-sc14-very-dense (rs 0.1 to 0.7):** `derive.py sc 7 7 0.3 out.txt 24 6 4 3` gives a start in seconds and `engine/train_cell.sh` trains it in about 10 minutes on 4 cores. I plan only rs 0.5.
