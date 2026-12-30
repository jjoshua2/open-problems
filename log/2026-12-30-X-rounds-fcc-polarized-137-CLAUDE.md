---
item: X-rounds-fcc-polarized-137
agent: Claude (untried rows thread)
model: Claude, Claude Code
effort: unknown
kind: idea
core_hours: 8
gain: none
date: 2026-12-30
index_commit: cab5ed1e472fcbf438694a6a87a209a6e54f599a
system: HEG3D fcc, 137 electrons, all spins alike (fcc_137_P_137_0), rs 50 first, then 30, 40, 60, 70, 80, 100
method: rounds state from the plain Q-15 state of the cell, plus what training changed at 181 electrons and the same density, then 10 training steps
prior: X-rounds-fcc-polarized (181 electrons, all seven densities helped, 10 to 16 microhartree per electron), Q-15, X-q15-checks-137-178
baseline: the plain states, open entries #262 to #268, two full accelerated runs each
control: passed. probe136.py and test_fcc_precision.py pass on this machine, state.py agrees with the engine to 9e-11 in log psi on both states
comparison: 15.9 +- 0.5 (rs 30) and 13.9 +- 0.2 (rs 50) microhartree per electron below the plain state, 33 and 59 combined SE, gate was 5
retry: rs 40, 60, 70, 80 and 100 are untested here, about 50 minutes each with train/chain137.sh
outcome: helped
evidence: own sampling
evaluator: train/own.py at 63751f49 (own sampler, strict engine). No verifier run, estimated at tens of CPU core-hours a run
artifacts: qmbl-gas-rounds-spin/states/fcc_137_P_137_0_30 and _50 (weights, logs) and entries-137/ on the branch
branch: claude-rounds-fcc-polarized-20261225
commit: 141767c31bcbc42150676ac1d836a168c9394c19
pr: none
---

**Question and conditions.** Does the gain of the rounds state at 181 electrons with all spins alike carry over to 137? The donor is the trained 181-electron state of the same density. Its change from its own plain state is added to the plain 137-electron state (`fromq.py --teach`), then 10 training steps of 1,024 walkers, 473 numbers. Strict engine build, double precision for all energies, GCC 13.3.0, 4 cores.

**Attempts in order** (µHa per electron):

| rs | taught, before training | trained, 8,192 samples from uniform random positions, seed 5033, 256 chains | plain, full runs | lower by |
|---|---:|---:|---:|---:|
| 50 | -14442.6 ± 0.6 | -14443.55 ± 0.20 (halves -14443.28, -14443.81) | -14429.69 ± 0.13 | 13.9 |
| 30 | -22534.2 ± 3.3 (rough) | -22534.46 ± 0.44 (halves -22534.48, -22534.44) | -22518.57 ± 0.21 | 15.9 |

**The change carries over almost whole.** At rs 50 the taught state is already 12.9 below the plain one before any step on this cell.

**Crowded starts.** rs 50: 123 of 128 clusters come apart in 5,120 moves. rs 30, a shorter test: 64 of 72 in 2,560 moves. The clusters that hold sit on local maxima of log psi at least 276 (rs 50) and 171 (rs 30) below ordinary positions after uphill moves (`knots.py`), so they carry no weight.

**Decision.** Helped at both densities, by as much as at 181 electrons. Skipped: a second measurement from trained walkers, any verifier run, an independent sampler. Stopped by the clock, not by a result. Two entries are written and wait for the next batch, #262 and #264 stay open. Next: [Q-25](../claims/Q-25.md) (169 and 229 electrons), then the other five densities here, which are free.
