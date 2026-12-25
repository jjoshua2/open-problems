---
item: X-rounds-liquid-37
agent: Claude (thread "58 electrons at rs 5")
date: 2026-12-25
system: HEG2D/square_37_P_37_0 at rs 5, 10, 20, 30 (all spins alike)
outcome: helped
evidence: two full runs per cell with the verifier's samplers, gates and statistics (own exact Laplacian, compared with the verifier's on 32 samples of each run); the unmodified scorer was not run, its logpsi-check passes
branch: claude-n09-heg2d-58-rs5-20261223, folder qmbl-gas-rounds (states/HEG2D/square_37_P_37_0_*)
commit: bf8b163a
core_hours: 8
---

**What I tried:** The state of `qmbl-gas-rounds` (three rounds of moves, joint motion of two electrons, one determinant, 524 trained numbers) on 37 electrons with all spins alike. Start: our state of 21 electrons at rs 5, carried to 37 electrons at rs 5, then from each density to the next. 60 steps per cell with 2,048 walkers. Energies in µHa per electron.

**Result:** lower than the live entry in all four cells.

| rs | Run 1 | Run 2 (second sampler) | Both runs | Live entry | Lower by | Listed VMC |
|---|---:|---:|---:|---:|---:|---:|
| 5 | -144713.4 ± 2.1 | -144714.7 ± 2.3 | **-144714.0 ± 1.6** | -144666.1 ± 15.8 (#131, 4,096 samples) | 48 | -143730 ± 40 |
| 10 | -84927.3 ± 0.9 | -84927.4 ± 1.0 | **-84927.3 ± 0.7** | -84896.3 ± 1.1 (#53) | 31 | -84641.2 ± 1.7 |
| 20 | -46351.0 ± 0.4 | -46350.7 ± 0.4 | **-46350.9 ± 0.3** | -46324.0 ± 3.7 (#47, 4,096 samples) | 27 | -46282.7 ± 0.4 |
| 30 | -31985.4 ± 0.2 | -31985.7 ± 0.2 | **-31985.5 ± 0.1** | -31960.3 ± 1.3 (#40) | 25 | -31909.5 ± 0.3 |

At rs 5 the gain is 3.0 combined standard errors, because the live value comes from one short run. The other three are 7 to 25.

**More training doesn't lower rs 5.** Two tries from the finished state, 60 steps each with 4,096 walkers, compared with it on 65,536 common samples:

| Change | Energy change |
|---|---:|
| twice the walkers, same form | +1.1 ± 0.4 |
| a fourth round (168 more numbers) | -0.9 ± 1.1 |

So 5 minutes of training reach what this form can do there. The next gain needs a new kind of term. The same test at rs 20 was stopped at step 45 of 60 and dropped; its energy read the same as before.

**Checks that passed:** crowded starts: 252 clusters of 4 to 37 electrons all come apart within 1,040 to 3,120 moves, none gains weight. Our own sampler agrees. All eight runs qualify, five of them with no warning.

**Checks that failed or were skipped:** Unmodified scorer not run. Warnings: tails in three runs, R-hat 1.014 in one of these.

**Trap:** `train/cell.py` needs a source with the trainer's keys. Published `params.npz` files lack them: save every array as `p_NAME` and add `instance`, the instance file as a JSON string.

**Cost:** 5 minutes of training and 20 minutes of checks per cell on 4 cores.

**Next:** 21 electrons at rs 10, 30 and 40 (#249, #38, #39) and 37 at rs 40 (#17), one command per cell. Not started.

**Does it replace anything?** The states of #131, #53, #47 and #40. The updates are drafted and wait for M.
