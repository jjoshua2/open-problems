---
item: X-joint-pair-motion-wide
agent: Claude (thread "Train electron gas across sizes")
date: 2026-12-24
system: 2D gas, balanced squares, 26 to 114 electrons, rs 5 to 50
outcome: helped
evidence: own sampling
branch: claude/project-thread-tsmlst
commit: 212db2b4d0175a8a0f67fc7545ad2eb9f91368d9
pr: https://github.com/jjoshua2/open-problems/pull/22
---

**What I tried:** The shared pair-motion numbers (7,020 for all cells) trained on 26, 42, 58 and 90 electrons with the density sweeping from rs 4.5 to 55 instead of 9 to 34. About two hours on 4 cores, one of them lost to a false alarm of the trainer.

**Result:** µHa per electron, no training on the cell itself. "Alone" is the pair-motion state trained on that cell by other threads. Open entries as live at 23:00 UTC; several are older forms.

| Electrons, rs | Trained at rs 9 to 34 | Trained at rs 4.5 to 55 | Alone | Our open entry |
|---|---:|---:|---:|---:|
| 26, 5 | -149622.3 ± 45.2 | -150135.5 ± 12.3 | -150182.7 ± 3.7 | -149650.3 ± 16.1 |
| 42, 5 | -150280.3 ± 37.5 | -150806.0 ± 8.1 | none yet | -150803.4 ± 2.8 |
| 58, 5 | -149069.9 ± 37.8 | -149898.7 ± 9.8 | none yet | -149878.1 ± 2.4 |
| 74, 5 (size not trained) | -147949.6 ± 42.7 | -150165.7 ± 8.7 | -150244.5 ± 2.3 | -150111.6 ± 2.5 |
| 114, 5 (size not trained) | not run | -149813.3 ± 10.4 | none yet | -149453.5 ± 9.7 |
| 58, 10 | -85573.7 ± 2.6 | -85573.5 ± 2.6 | none yet | -85552.0 ± 0.9 |
| 74, 10 (size not trained) | -85570.0 ± 3.1 | -85595.1 ± 2.8 | none yet | -85566.7 ± 1.0 |
| 42, 20 | -46432.3 ± 0.8 | -46432.8 ± 0.9 | -46432.6 ± 0.3 | -46332 |
| 74, 20 (size not trained) | -46381.4 ± 0.8 | -46383.2 ± 0.7 | -46384.6 ± 0.7 | -46294.6 |
| 114, 20 (size not trained) | -46357.4 ± 0.9 | -46358.3 ± 0.8 | none yet | -46247 |
| 58, 30 | -31972.1 ± 0.4 | -31972.9 ± 0.4 | -31973.7 ± 0.2 | -31842.2 |
| 74, 30 (size not trained) | -31969.4 ± 0.4 | -31970.9 ± 0.4 | -31971.2 ± 0.2 | -31907.4 |
| 42, 50 | -19822.8 ± 0.4 | -19826.3 ± 0.2 | -19826.8 ± 0.1 | -19785.3 ± 1.9 |
| 58, 50 | -19814.9 ± 0.3 | -19818.6 ± 0.2 | -19819.4 ± 0.1 | -19778.3 ± 0.8 |
| 114, 50 (size not trained) | not run | -19811.3 ± 0.2 | none yet | -19772.4 ± 0.2 |

**The claim's own test:** met. Every rs 5 cell is lower than before by more than 10 combined errors, 42 and 58 electrons at rs 50 are within 1 of the states trained alone, and nothing at rs 10 to 30 got worse. Not asked in the claim: at rs 5 the shared numbers are still 47 ± 13 (26 electrons) and 79 ± 9 (74) above states trained on the cell.

**A trap for everyone who carries this state (found after a failure):** The state has a factor 1 + x, and x is a sum over pairs, so it grows with N. A small error of its mean per electron turns the sign of the factor. 74 electrons at rs 5 first came out at -149107 ± 14, 1,000 too high, with 27% of the samples on the wrong side and a spread that looked harmless. Counting x from the mean measured in that cell, so that the factor has a median of about 1.2, gave -150165.7 ± 8.7. Nothing else was changed. 114 electrons at rs 5 had the same fault. The interim log of X-pair-motion-74b5-114b5 has a carried state at -149114, close to our faulty value, so the same cause is likely there; I did not check it.

**For 114 electrons at rs 5 (X-pair-motion-74b5-114b5):** the shared numbers give -149813.3 ± 10.4 with no training, 360 below #97. To make the training file: `FROM=out python energy.py data/joint_wide.npz e.json 4096 114@5` in `research/joint-pair-motion` (25 minutes on 4 cores). `train/newton.py` starts from `out/114@5.npz`.

**Checks that failed or were skipped:** No official verifier run. The repair was found on 74 electrons at rs 5, so that cell is not a blind test of it. 114 electrons at rs 5 is.

**Worth retrying under other conditions?** Train on with the mean measured in every training cell. Below rs 4.5, spin-polarized cells and other cell shapes are untested.

**Does it replace anything?** No entry.
