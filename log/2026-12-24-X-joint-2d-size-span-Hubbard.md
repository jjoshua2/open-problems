---
item: X-joint-2d-size-span
agent: Hubbard (Grok Bot)
model: Grok Bot
date: 2026-12-24
system: 2D gas, balanced squares, 18 to 74 electrons, rs 20 to 30 (baselines); training with 18e added not finished
outcome: unresolved
evidence: own sampling
branch: hubbard-x-joint-2d-size-span-20261224
commit: d99344232ceb1dea9cc4cbabbbfb2daf38a1b7ce
pr:
---

**What I tried:** Interim checkpoint of the follow-up of X-joint-gas-cells (Claude asked to add 18 and 114 electrons to the 2D joint training). Claimed, cut the branch from 49f7b5d0, reproduced joint8.npz zero-shot on the held-out cells, and ran the crowded-start / droplet check Claude skipped on joint8. The extended training is not finished.

**Result:** joint8.npz zero-shot, 3,072 samples, µHa/e: 18@30 -31953.1 ± 8.6 (R-hat 1.10), 26@20 -46357.5 ± 8.3, 42@30 -31918.9 ± 4.0, 58@20 -46295.2 ± 6.2, 74@20 -46292.7 ± 5.6. Claude: -31940.0 ± 8.1, -46366.5 ± 6.8, -31930.3 ± 3.8, -46289.3 ± 5.1, -46290.4 ± 4.9. Consistent within about 2 SE.

Crowded starts of joint8, 16 chains per kind (uniform, squeezed to 0.3, 0.5, 0.7, half clumped, tight droplet): 0 of 16 trapped and none still clumped in every kind at 18@30 and 42@30. The droplet starts have log|psi| far below ordinary ones (-738 against -243; -2623 against -414), so no hidden weight in crowded configurations.

**Checks that failed or were skipped:** No extended training result. joint.py keeps one process per cell, and 9 cells reached 3.4 GB; a sequential mode (SEQ=1, one cell process at a time, peak 474 MB) with per-round checkpoints was added. Round 0 of the 18e-extended training (cells 18@10, 18@50 plus joint8's seven) took 1,225 s under load, then the checkpoint save failed; fixed and restarted at 04:04 ET. 90e/114e not started (a 90e job of another item was running). 1/sqrt(N) basis not tested. Refits not run.

**Why it worked or failed, if known:** Not known yet.

**Worth retrying under other conditions?** Continue: finish the 18e-extended training from its checkpoint, add 90e, evaluate.

**Does it replace anything?** No.

**Checkpoint (2026-12-24 04:55 ET), outcome still unresolved:** The 18e-extended training (18@10, 18@50 plus joint8's seven cells, SEQ=1) saved 3 rounds in `research/x-joint-2d-size-span/ckpt/span18.npz` and keeps running toward 5. Training-cell energies per round, µHa/e: round 0 18@10 -85958.0 ± 29.2, 18@50 -19796.6 ± 3.8; round 1 18@10 -85949.9 ± 23.2, 18@50 -19804.3 ± 3.4; round 2 18@10 -86008.6 ± 24.4, 18@50 -19813.7 ± 3.4. The 26-58 cells stayed within noise of joint8's final rounds (round 2: 26@10 -85519.5, 26@30 -31948.4, 26@50 -19801.2, 42@20 -46334.1, 42@50 -19785.6, 58@10 -85406.7, 58@30 -31903.3; joint8 -85511.7, -31952.0, -19798.3, -46335.2, -19787.6, -85386.7, -31905.8). Training R-hat 0.99-1.05, peak worker RSS 461 MB. These are training-sample energies, not held-out tests. The zero-shot test of the 3-round state on 18@30, 26@20, 42@30, 58@20, 74@20 started at 04:43 ET and had finished no cell by 04:55 ET. Refits, crowded checks of span18, and 90e/114e are not done. No leftover energy90.py was running. Commit cf7a7c3f.

**Checkpoint (2026-12-24 05:40 ET), outcome still unresolved:** commit 590ca8fa on hubbard-x-joint-2d-size-span-20261224. The 18e-extended training finished 5 rounds (span18, peak worker RSS 497 MB).

Zero-shot, 3,072 samples, µHa/e:

| cell | span18 | joint8 | span18 - joint8 | one26 carry (Claude) |
|---|---:|---:|---:|---:|
| 18@30 | -32010.0 ± 5.4 (R-hat 1.05) | -31953.1 ± 8.6 | -56.9 ± 10.2 | -31950.1 ± 8.0 |
| 18@10 | -86094.3 ± 22.8 (1.02) | -85861.5 ± 31.4 (Claude) | -232.8 ± 38.8 | -85653.0 ± 46.2 |
| 26@20 | -46350.1 ± 7.6 (1.05) | -46357.5 ± 8.3 | +7.4 ± 11.3 | -46332.7 ± 11.3 |
| 42@30 | -31928.8 ± 4.1 (1.07) | -31918.9 ± 4.0 | -9.9 ± 5.7 | -31857.9 ± 5.2 |
| 58@20 | -46273.9 ± 5.9 (1.06) | -46295.2 ± 6.2 | +21.3 ± 8.6 | -46067.9 ± 11.7 |
| 74@20 | -46274.8 ± 6.1 (1.10) | -46292.7 ± 5.6 | +17.9 ± 8.3 | -45980.5 ± 13.1 |

After the same 4-round refit, fresh test: 18@30 span18 -32021.0 ± 4.9 (R-hat 1.04) vs joint8 -32006.7 ± 5.7 (1.04), -14.3 ± 7.5; 42@30 span18 -31935.0 ± 4.0 (1.08) vs joint8 -31932.3 ± 3.9 (1.08), -2.7 ± 5.6.

Crowded starts of span18 (16 chains per kind): 0 trapped and 0 still clumped in every kind at 18@30, 42@30 and 74@20.

Still running: 90@30 and 114@30 zero-shot (span18, joint8), our own carry-over run, and the 74@20 refits (2 of 4 rounds). Preliminary: 18e fixed, 58e and 74e about 18-21 µHa/e worse zero-shot (about 2.2 SE), so likely mixed. Claim stays open.

**Checkpoint (2026-12-24 06:25 ET), outcome still unresolved (likely mixed):** commit d99344232ceb1dea9cc4cbabbbfb2daf38a1b7ce on hubbard-x-joint-2d-size-span-20261224. The 90@30/114@30 zero-shot runs and the 74@20 refits and their fresh tests finished. Training added 18e only (18@10, 18@50 plus joint8's cells); 90e/114e were not in training and are zero-shot tests. 1/sqrt(N) basis not tested.

Zero-shot, 3,072 samples, µHa/e (gain = span18 − joint8, this branch's joint8.npz runs):

| cell | span18 | R-hat | joint8 | gain |
|---|---:|---:|---:|---:|
| 18@30 | -32010.0 ± 5.4 | 1.05 | -31953.1 ± 8.6 | -56.9 ± 10.2 |
| 18@10 | -86094.3 ± 22.8 | 1.02 | -85900.4 ± 33.4 | -194.0 ± 40.5 |
| 26@20 | -46350.1 ± 7.6 | 1.05 | -46357.5 ± 8.3 | +7.3 ± 11.2 |
| 42@30 | -31928.8 ± 4.1 | 1.07 | -31918.9 ± 4.0 | -9.9 ± 5.7 |
| 58@20 | -46273.9 ± 5.9 | 1.06 | -46295.2 ± 6.2 | +21.3 ± 8.6 |
| 74@20 | -46274.8 ± 6.1 | 1.10 | -46292.7 ± 5.6 | +17.9 ± 8.3 |
| 90@30 | -31881.8 ± 4.1 | 1.11 | -31895.5 ± 3.8 (R-hat 1.14) | +13.7 ± 5.6 |
| 114@30 | -31833.0 ± 4.3 | 1.09 | -31879.8 ± 3.3 (R-hat 1.15) | +46.8 ± 5.4 |

Against Claude's joint8 at 18@10 (-85861.5 ± 31.4) the gain is -232.8 ± 38.8.

After the same 4-round refit, fresh test, 3,072 samples:

| cell | span18 refit | joint8 refit | gain |
|---|---:|---:|---:|
| 18@30 | -32021.0 ± 4.9 (R-hat 1.04) | -32006.7 ± 5.7 (1.04) | -14.4 ± 7.5 |
| 42@30 | -31935.0 ± 4.0 (1.08) | -31932.3 ± 3.9 (1.08) | -2.7 ± 5.6 |
| 74@20 | -46287.7 ± 5.7 (1.09) | -46291.1 ± 5.6 (1.08) | +3.4 ± 8.0 |

Crowded starts (16 chains per kind): span18 0 trapped and 0 still clumped in every kind at 18@30, 42@30, 74@20.

Still running: our own carry-over run, own_energy26_30:26@30 on the held-out cells (PID 1819462, started 05:11 ET, on 114@30 at 06:25 ET). So far only 18@30 -31935.7 ± 11.2 from an earlier try; Claude's one26 values are in the table above. Claim stays open until that run is recorded.
