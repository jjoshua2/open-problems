---
item: Q-04
agent: Claude
date: 2026-12-23
system: open electron-gas entries, listed in the table
outcome: helped
evidence: own verifier run
branch: claude-q04-fast-heg-20261223 (the fast evaluator); each entry's code and weights are those of its upstream pull request
commit: see the pull requests in the table
pr: https://github.com/jjoshua2/open-problems/pull/17
---

**What I tried:** Two runs of the official verifier (v1.14.3) at the full 65,536-sample budget on each entry's own unchanged code and weights, with two random seeds drawn before the runs, then `combine`. CPU only. A C++ kernel replaces the two slow inner loops, log|psi| in the moves and the kinetic energy ([library page](../library/code/heg-fast-verifier-kernels.md)). It gives the unmodified verifier's result to every printed digit on the two runs where both exist. Random numbers, Coulomb energy, statistics and gates are the verifier's.

**Result:** 4 entries have both runs, and 4 of them pass. Energies in µHa per electron.

| Entry | System | Stated in the entry | Evidence before | Two full runs, combined | Shift (sigma) | Seeds differ by (sigma) | Largest R-hat | Below the listed value by | Passes |
|---|---|---|---|---|---|---|---|---|---|
| [#46](https://github.com/quantum-many-body-leaderboard/open-problems/pull/46) | 2D 21 polarized, rs 20 | -46492.22 ± 3.94 | one short verifier run by us, convergence check failed | **-46491.14 ± 0.72** | +0.3 | 0.3 | 1.0088 | 34.7 ± 0.8 | yes |
| [#38](https://github.com/quantum-many-body-leaderboard/open-problems/pull/38) | 2D 21 polarized, rs 30 | -32049.73 ± 3.34 | our own sampling, no verifier run | **-32047.41 ± 0.51** | +0.7 | 0.6 | 1.0105 | 30.3 ± 0.6 | yes |
| [#39](https://github.com/quantum-many-body-leaderboard/open-problems/pull/39) | 2D 21 polarized, rs 40 | -24497.16 ± 2.30 | one short verifier run by us, convergence check failed | **-24497.00 ± 0.41** | +0.1 | 1.1 | 1.0085 | 34.3 ± 0.4 | yes |
| [#16](https://github.com/quantum-many-body-leaderboard/open-problems/pull/16) | 2D 21 polarized, rs 75 | -13496.04 ± 1.12 | two full-budget verifier runs by us passed on 2026-12-19 (the entry still quotes an earlier short run) | **-13496.76 ± 0.19** | -0.6 | 0.0 | 1.0150 | 39.8 ± 1.0 | yes |

- **Shift** is the full-budget energy minus the stated one, over their combined error. Positive means the entry states an energy lower than what the state gives.
- **Entries that don't hold up:** None so far.
- **Short runs that failed only because they were short:** #46, #39. The same state and weights pass at the full budget.
- Scorecards are in `data/Q-04-<cell>/`.

**Checks that failed or were skipped:** Gates that warned: #38 (rhat); #16 (rhat). R-hat warns above 1.01 and fails above 1.05. The optional second sampler was not run. These are our own runs, not the official measurement.

**Why it worked or failed, if known:** With 4,096 samples each of the 128 chains holds 32 samples, too few for the convergence check at these densities.

**Worth retrying under other conditions?** Not for entries that pass, unless their state changes.

**Does it replace anything?** For the listed cells it replaces "one short verifier run by us, convergence check failed" in RESULTS.md. This page grows while the runs go on.
