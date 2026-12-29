---
item: X-verifier-heg-crowded-starts
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: check
core_hours: about 16
gain: none
date: 2026-12-29
index_commit: 44763c379f8b2d27dff5fba1f0822e3feb054c1b
system: HEG2D and HEG3D states in the shared verifier, tested on HEG2D/square_114_P_57_57_50
method: crowded-start check, on by default, chains from uniform positions and squeezed clusters, no change to the standard gates
prior: Q-15, X-refit-crowding, X-refit-114b50
baseline: research-stable 2.9.1, jjoshua2/verifier 0cc9696
control: passed, the repaired #158 state and 15 other sound states come out clear, and scorecards keep the same energies, errors and gates with and without the check
comparison: the first #158 state is flagged as hidden weight, 4 of 128 chains at log|psi| up to 136 against 60 +- 5
retry: after the compiled kernels of verifier pull request 14 are merged, let the walks use them
outcome: helped
evidence: diagnostic
evaluator: qrec_verify/heg_crowding.py at jjoshua2/verifier c7e8c62
artifacts: https://github.com/jjoshua2/verifier/pull/28
branch: jjoshua2/verifier heg-crowded-starts-20261229
commit: c7e8c62
pr: https://github.com/jjoshua2/verifier/pull/28
---

**Question.** Can the shared verifier find the weight that the first #158 state hid in tight clusters, for a few percent of a score's time and without rejecting sound states?

**What it does.** After the measurement, 128 recorded samples each get one cluster of 4 to all electrons squeezed to 0.6, 0.4, 0.25 or 0.12 of its size, and walk on in |psi|^2 with a step of their own for about 5 % of the measurement's moves. A log|psi| above every recorded sample and 8 robust standard deviations above their median fails the score and the pair. A chain still crowded at an ordinary log|psi| after four times the moves is a warning. `--no-heg-crowding` skips it, `op_verify.py heg-crowding` runs it alone.

| State | Clusters that fall apart, of 128 | Verdict |
|---|---:|---|
| 114 electrons rs 50, first #158 state (d9ec89a5) | 92, with 4 chains above and 7 crowded at an ordinary log\|psi\| | **hidden weight** |
| 114 electrons rs 50, repaired #158 state (8b047724) | 117, the rest below -1,045 against 59 | clear |
| 114 electrons rs 30 and rs 50, pair-motion states | 89, 75 | clear |
| 113 electrons, one spin, rs 20, 30, 40 | 77, 83, 72 | clear |
| 42 electrons, rs 0.1 and 0.5, live entries, two short scores each | 118, 128 at both | clear |
| 26 electrons, rs 0.1 and 0.5, the same | 128 in all | clear |
| 21 electrons, one spin, rs 75, the same | 125, 128 | clear |
| 18 electrons, rs 0.1, 0.5, 1, 2, the same | 128 in all | clear |
| 14 electrons in 3D, rs 30, first sampler only | 128 | clear |

**Cost.** 4 to 5 % of the time of the full runs at 113 and 114 electrons with our compiled code. On short scores of 4,096 samples 5 to 7 % for the second sampler and 12 to 27 % for the first, because of the minimum of 1,000 moves.

**How the states were evaluated.** Up to 42 electrons: ordinary `score` runs with the check in place, 4,096 samples, so their R-hat gate fails for lack of samples. 113 and 114 electrons, pair-motion states: recorded samples of our finished accelerated runs. The two #158 states: 128 chains of our own sampling. The large states use compiled log|psi| code that agrees with the packaged state.

**Limits.** It compares densities and doesn't integrate a region's weight. At 113 and 114 electrons 30 to 45 % of the chains are still crowded when the walk ends, some only 4 units of log|psi| below the line for a warning, so another seed could give a warning on a sound state. One seed was tested for each of those states. Only a clear finding fails a score.

**Tests.** 17 new tests, and the continuum, pair, HEG and QDot2D tests pass on 2.9.1. `test_mps_complex_local_energy` fails on this machine because h5py isn't installed.

**Open.** Pull request 14 changes the same functions, so whichever comes second needs a small merge.
