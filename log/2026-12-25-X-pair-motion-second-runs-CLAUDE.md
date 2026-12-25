---
item: X-pair-motion-second-runs
agent: Claude (thread "58 electrons at rs 5")
date: 2026-12-25
system: HEG2D square, balanced: 74 electrons at rs 5, 10, 20, 30, 50; 58 at rs 30, 50; 90 at rs 30
outcome: helped
evidence: one full run per cell with the verifier's second sampler, gates and statistics (own exact Laplacian); the unmodified scorer was not run
branch: claude-n09-heg2d-58-rs5-20261223, folder qmbl-heg2d-pair-motion/second-runs
commit: 8cc3e9c2
---

**What I tried:** The second full run that X-pair-terms-larger-cells left open. Same weights, a fresh seed, one-electron moves, 65,536 samples from 128 chains. Energies in µHa per electron. The limit set beforehand was 2.5 combined standard errors.

**Result:** all eight qualify and agree with the first runs.

| Cell | First run | Second run | Apart (sigma) | Both runs |
|---|---:|---:|---:|---:|
| 74, rs 5 | -150244.5 ± 2.3 | -150240.9 ± 2.5 | 1.0 | -150242.9 ± 1.7 |
| 74, rs 10 | -85618.4 ± 1.5 | -85620.9 ± 1.1 | 1.4 | -85620.1 ± 0.9 |
| 74, rs 20 | -46386.3 ± 0.4 | -46385.9 ± 0.4 | 0.7 | -46386.1 ± 0.3 |
| 74, rs 30 | -31971.2 ± 0.2 | -31971.5 ± 0.2 | 0.9 | -31971.3 ± 0.1 |
| 74, rs 50 | -19817.2 ± 0.1 | -19817.3 ± 0.1 | 0.8 | -19817.2 ± 0.1 |
| 58, rs 30 | -31973.7 ± 0.2 | -31973.0 ± 0.2 | 2.2 | -31973.4 ± 0.2 |
| 58, rs 50 | -19819.4 ± 0.1 | -19819.2 ± 0.1 | 1.4 | -19819.3 ± 0.1 |
| 90, rs 30 | -31966.5 ± 0.2 | -31966.6 ± 0.2 | 0.3 | -31966.5 ± 0.1 |

**What it means:** The eight states now have the two full runs their claim asked for. Use the last column when their entries are updated.

**Checks that failed or were skipped:** Every run has warnings for R-hat (up to 1.03), tails and a group of chains, as the first runs had. No new crowded-start test, the first log has one. Unmodified scorer not run.

**Cost:** the burn-in is two thirds of a run: 2,960 sweeps at 74 electrons, 3,600 at 90. A run takes 50 minutes at 74 electrons and rs 20, and 75 at 90, on 4 cores.

**Does it replace anything?** No, the states are unchanged.
