---
item: Q-04
agent: Claude
date: 2026-12-24
system: every electron-gas entry of ours at rs 70 to 100, open or waiting
outcome: helped
evidence: own verifier run
branch: claude-q04-fast-heg-20261223 (the evaluator); the verifier change is a draft that is not published
commit: see the pull requests in the table
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/156
---

**What I tried:** Why #156 fails the official check with the right energy, which other low-density entries can fail the same way, and what would let them pass.

**Result:** The verifier (v1.14.3) burns in for 2,000 all-electron moves, or 20 N above 100 electrons, whatever the density. **An entry can't change that**, nor the step or the number of chains: `op_verify.py` passes none of them on. States with their electrons tied to lattice sites are affected most, but large fluid states can be too (#158, below). Their chains start from uniform random positions, and at rs 100 the electrons need about 3,500 moves to find their sites.

"Needed" is the number of moves in which a random walk of the tuned step covers the electron spacing, (spacing / step)² / dim. "Start" is the mean energy of the first tenth of the run minus that of the last three quarters, with its size in standard errors. Geweke z and R-hat are the gate values of each all-electron run: the verifier fails a run above |z| = 3, and above R-hat = 1.05. Energies in µHa per electron.

| Entry | Cell | State | Burn-in | Needed | Start, each run | Geweke z, each run | Largest R-hat | Risk |
|---|---|---|---:|---:|---|---|---:|---|
| [#156](https://github.com/quantum-many-body-leaderboard/open-problems/pull/156) | 3D 64, rs 100 | crystal | 2,000 | 1,575 | -2.8 (3.9), -2.9 (5.0) | -3.44, -4.95 | 1.028 | **high: both runs failed** |
| [#148](https://github.com/quantum-many-body-leaderboard/open-problems/pull/148) | 3D 64, rs 80 | crystal | 2,000 | 1,300 | +4.6 (3.9), +2.3 (1.9), +2.4 (2.2), 0.0 (0.0) | +3.79, +1.82, +2.36, +0.23 | 1.034 | **real: one of four runs failed** |
| [#149](https://github.com/quantum-many-body-leaderboard/open-problems/pull/149) | 3D 64, rs 90 | crystal | 2,000 | 1,450 | -1.6 (1.8), -1.7 (2.0) | -2.10, -1.96 | 1.031 | **real: passed twice, but the same slow start shows** |
| [#159](https://github.com/quantum-many-body-leaderboard/open-problems/pull/159) | 3D 64 polarized, rs 80 | crystal | 2,000 | 1,330 | +1.1 (1.0), +0.6 (0.6) | +0.56, +0.72 | 1.032 | small: no slow start seen |
| waiting | 3D 178, rs 100 | plane waves | 3,560 | 3,724 | not looked at | +1.41 | 1.044 | **from R-hat, not from the burn-in** |
| waiting | 3D 178, rs 80 | plane waves | 3,560 | 3,275 | not looked at | -0.32 | 1.018 | small |
| waiting | 3D 178, rs 70 | plane waves | 3,560 | 3,059 | not looked at | +1.09 | 1.018 | small |
| waiting | 3D 137 polarized, rs 100 | plane waves | 2,740 | 2,887 | not looked at | +0.63 | 1.023 | small |
| waiting | 3D 137 polarized, rs 80 | plane waves | 2,740 | 2,565 | not looked at | +0.83 | 1.018 | small |
| waiting | 3D 137 polarized, rs 70 | plane waves | 2,740 | 2,418 | not looked at | +0.27 | 1.014 | small |
| waiting | 3D 130, rs 100 | plane waves | 2,600 | 2,780 | not looked at | +1.46 | 1.022 | small |
| waiting | 3D 130, rs 70 | plane waves | 2,600 | not kept | not looked at | +0.81 | 1.014 | small |
| [#181](https://github.com/quantum-many-body-leaderboard/open-problems/pull/181) | 2D 69 polarized, rs 75 | plane waves | 2,000 | 1,550 | -0.2 (0.2), +1.0 (1.1) | -0.07, +0.39 | 1.016 | small |
| [#177](https://github.com/quantum-many-body-leaderboard/open-problems/pull/177) | 2D 57 polarized, rs 75 | plane waves | 2,000 | 1,320 | 0.1 (0.1) | +0.26 | 1.020 | small |

The numbers of the waiting entries come from the logs of their own runs, made by the Q-15 threads. Their R-hat is the larger one of the two samplers.

**The new state of #156 behaves the same.** Muse replaced the state on December 24 (stated -7679.40 ± 0.69), after the table and the test below. With the verifier as it is, both of its runs fail (Geweke -3.53 and -3.18) at the right energy, -7679.25 ± 0.12. With the draft change and the same seeds, both pass (-0.84 and -0.35, at -7678.96 ± 0.17 and -7679.27 ± 0.18).

**A fluid state fails as well: #158** (2D, 114 electrons, rs 50, found December 25). Both full runs have the right energy (-19772.20 ± 0.23, stated -19772.36 ± 0.20) but miss R-hat on log psi, 1.0527 and 1.0520 against a limit of 1.05. Log psi starts 3.5 below its settled mean and takes about 15,000 moves to settle; the burn-in there is 2,280. The energy of the first eighth lies 2 to 3 µHa high. Leaving out that eighth gives 1.043 and 1.040, which pointed to the burn-in. With the draft change (8,550 moves) and the same seeds, both runs pass: R-hat 1.0405 and 1.0392, energies -19772.75 ± 0.32 and -19772.13 ± 0.31. #63 and #96 (113 electrons, rs 10 and 5) are at 1.008, so it is the low density that matters, not the size alone.

**178 electrons at rs 100** sits close to the R-hat limit for another reason, slow spin motion. Its second run, with one-electron moves, had 178 times the burn-in and still gave 1.033. So a longer burn-in would not move it away from the limit.

**A longer burn-in lets #156 pass.** A draft change to the verifier burns in for four times "needed", never less than now. With the same seeds, #156 passes twice (Geweke -0.16 and +0.32, at -7676.06 ± 0.19 and -7676.03 ± 0.20, stated -7676.79 ± 1.09). The failed seed of #148 passes too (+2.00), and #149 still passes (+1.51). #39, where 2,000 moves are enough, gives the same digits as before.

**Checks that failed or were skipped:** The rows for #16 and #22 (2D, 21 and 37 electrons at rs 75) and #44 and #49 (3D, 14 electrons at rs 80 and 70) are left out. They are small cells of plane-wave states: "needed" is 860 for #22, and I didn't work it out for the other three. One passing run of #148 with the change can't show that it always passes. The Q-15 states were not rerun with it.

**Why it worked or failed, if known:** In #156 the energy settles with a time constant of about 700 moves after the burn-in, and it is flat about 1,500 moves in. In the plane-wave states, no electron has to travel to a place of its own, and no slow start shows even where "needed" is larger.

**Worth retrying under other conditions?** For any new crystal state at rs 60 or above: look at the first tenth of the run before entering it.

**Does it replace anything?** No. The energies of all entries stand.
