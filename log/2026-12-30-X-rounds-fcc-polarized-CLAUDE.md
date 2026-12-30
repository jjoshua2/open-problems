---
item: X-rounds-fcc-polarized
agent: Claude (untried rows thread)
model: Claude, Claude Code
effort: unknown
kind: idea
core_hours: 55
gain: none
date: 2026-12-30
index_commit: 43fa726ed2047da1985c59441a4f7fd530a3c8a9
system: HEG3D fcc, 181 electrons, all spins alike (fcc_181_P_181_0), rs 30, 40, 50, 60, 70, 80, 100
method: rounds state (two rounds of moves, no spin waves or pair lifts) from the plain Q-15 state, trained at rs 50 and carried to the other densities, then trained there
prior: X-rounds-fcc-liquids and X-rounds-fcc-184 (polarization 0 to 0.5 helped, 0.75 missed without training), Q-15, X-rounds-float-audit. Goes on from log/2026-12-25-X-rounds-fcc-polarized-CLAUDE.md (rs 50 only)
baseline: the plain Q-15 state of the same row, entries #481 to #487, two full accelerated runs each (X-q15-checks-181)
control: passed. Old and strict engine builds agree to 2e-12 in log psi on 192 configurations at rs 50 on this machine, and state.py agrees with the engine to 3e-8 at all seven rows
comparison: 15.8, 14.8, 13.7, 12.5, 12.1, 11.4 and 10.3 microhartree per electron below the plain state at rs 30, 40, 50, 60, 70, 80, 100, each more than 40 combined SE, gate was 5
retry: a full pair once an evaluator is fast enough for this form, or 137 electrons with all spins alike
outcome: helped
evidence: own sampling
evaluator: train/own.py at 40c5cf38 (own sampler, strict engine). No verifier run, estimated at about 100 CPU core-hours a run
artifacts: qmbl-gas-rounds-spin/states/fcc_181_P_181_0_*/ (weights, logs) and entries-181/ on the branch, copies in the project files heg3d-fcc-checks-181/
branch: claude-rounds-fcc-polarized-20261225
commit: 6557bb4285584c02c34a9ba30fdd380e882273c3
pr: none
---

**Question and conditions.** Does the rounds state help the other six densities of 181 electrons with all spins alike, as it did at rs 50? Start: the plain Q-15 states in the new numbers, plus what training changed at the neighbouring density (`fromq.py --teach`), then 16 training steps of 1,024 walkers. 475 numbers. Order: 50 to 60, 70, 80, 100, then 50 to 40, 30. Engine: strict build of `fd7178a1`, double precision for all energies, GCC 13.3.0, Xeon 2.3 GHz, 4 cores. The numbers were fixed before both measurements. Rule: more than 5 combined SE and 3 µHa below the plain state, and no hidden crowded weight.

**Attempts in order** (µHa per electron, 8,192 samples a run):

| rs | from trained walkers, seed 3011 | from uniform random positions, seed 4022 | both | plain, full runs | lower by |
|---|---:|---:|---:|---:|---:|
| 60 | -12260.81 ± 0.12 | -12260.84 ± 0.13 | -12260.82 ± 0.09 | -12248.33 ± 0.11 | 12.5 |
| 70 | -10661.71 ± 0.10 | -10661.93 ± 0.10 | -10661.82 ± 0.11 | -10649.68 ± 0.09 | 12.1 |
| 80 | -9437.01 ± 0.08 | -9436.93 ± 0.08 | -9436.97 ± 0.05 | -9425.54 ± 0.08 | 11.4 |
| 100 | -7682.48 ± 0.06 | -7682.47 ± 0.06 | -7682.48 ± 0.04 | -7672.22 ± 0.06 | 10.3 |
| 40 | -17583.92 ± 0.23 | -17583.87 ± 0.22 | -17583.90 ± 0.16 | -17569.05 ± 0.14 | 14.8 |
| 30 | -22525.90 ± 0.36 | -22526.23 ± 0.38 | -22526.07 ± 0.26 | -22510.24 ± 0.19 | 15.8 |
| 50 | -14439.16 ± 0.16 (Dec 25, seed 21) | -14438.99 ± 0.16 | -14439.07 ± 0.11 | -14425.40 ± 0.09 | 13.7 |

At rs 70 the combined error is widened by 1.53, the scatter of the two runs. The first runs have 512 chains, the second 256.

**A run that doesn't count.** rs 50, 512 walkers from uniform random positions, 2,000 moves along the drift, seed 3011: -14476.15 ± 4.34, halves -14513.12 and -14439.18. Repeated with every walker watched: after 300 moves 135 of the 512 had not moved for 100 moves, at log psi 324 to 701 below the average, where the drift is huge and every move is refused. Their local energies are far off. Plain moves bring them up. So `own.py --random` now makes plain moves until no walker is far below, then moves along the drift. **Lesson for any sampler with drift: check that no walker stands still after a random start. The mean acceptance (0.6 here) hides it.**

**Crowded starts.** 128 clusters of 4 to 181 electrons each. All come apart at rs 40, 50, 60 and 70. After 5,120 plain moves 15 (rs 30), 2 (rs 80) and 4 (rs 100) still held, clusters of 20 to 64 electrons. `knots.py` pushed 48 such clusters uphill only: the ones that hold sit on local maxima at least 183, 178 and 560 below the average log psi of ordinary positions, so they carry no weight.

**Smaller finding.** `fromq.py --teach` failed on states with one spin (empty waves of the spin density). Fixed on the branch.

**Decision.** Helped at all seven densities. The gain over the plain state falls from 15.8 to 10.3 as the gas gets thinner, about half of what the same form gives with both spins. Taking over a neighbour's changes gave nearly all of it: at rs 60 the first samples before any training stood at -12259.1 ± 0.8, and 16 steps added about 2. The fault of [X-rounds-fcc-strict-recheck](2026-12-30-X-rounds-fcc-strict-recheck-CLAUDE.md) (spin order not settled) can't occur with all spins alike, and the two kinds of start agree. Not done: any verifier run, `evaluate()` or an independent sampler. New entries are written for all seven and wait for the next batch. #481 to #487 stay open. Next: a full pair when an evaluator for this form is fast enough. 137 electrons are free for anyone.
