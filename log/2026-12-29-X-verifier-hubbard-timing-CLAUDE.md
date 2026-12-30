---
item: X-verifier-hubbard-timing
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
model: Claude, Claude Code
effort: unknown
kind: check
core_hours: 0.7
gain: none
date: 2026-12-29
index_commit: 165fd3793a7fd8f4e62aa08bb366d0dfd332e906
system: verifier infrastructure, full research pairs of Hubbard states on CPU
method: split the time of sweeps and local energies into the state's code, the host wrapper and the rest
prior: X-heg-verifier-efficiency (gas), X-spin-634-host-v2 (repeated inputs of a C spin state), X-verifier-lattice-resume
baseline: research-stable 2.9.1, 0cc96966e85493fce7f28d19c43e365bd15eec0d
control: the same script on 2.9.1 and on pull request 22, same state, seed and configurations, everything else on the machine paused
comparison: pull request 22 makes a 118+118 pair about 1.09 times faster (8.1 to 7.4 h, projected). A verifier that took no time at all would add at most 1.13 times. Below the gate of 1.3
retry: a Hubbard state without its own treatment of repeated or related configurations, where rows cost the same everywhere
outcome: failed
evidence: diagnostic
evaluator: no energy was scored
artifacts: https://github.com/jjoshua2/open-problems/tree/research-index/audit/verifier-hubbard-timing
branch: research-index
commit: this one
pr: https://github.com/jjoshua2/verifier/pull/22 (the part that helped)
---

**Question and conditions.** Where does a full Hubbard pair spend its time, and can the verifier's share be cut enough without changing a sample, seed, threshold or budget? Two of our states with a C++ host (determinant with backflow times a two-body response): 16x16 with 118+118 electrons and 8x48 with 176+176, U = 8. Four CPU cores, chunk size 49,152. Timings are measured on one or two sweeps and 104 to 208 energies. Hours are projected from them.

| State and evaluator pin | First sampler | Second sampler | Pair | Share of the state's own code |
|---|---:|---:|---:|---:|
| 118+118, 2.9.1 | 3.80 h | 4.28 h | 8.1 h | 81% |
| 118+118, pull request 22 | 3.54 h | 3.85 h | 7.4 h | 88% |
| 8x48, pull request 22 | 7.0 h | 8.4 h | 15.5 h | 89% |

[Raw timings and scripts](../audit/verifier-hubbard-timing/README.md).

**Attempts in order.**

1. **No rounding of integer configurations.** Same values. It takes the wrapper from between 6 and 15% of each step to under 1%. In pull request 22.
2. **Skip rows with zero weight in the second estimator, as `--spin-compact` does for spins.** NetKet pads 16x16 to 945 rows per energy, and about 600 are real. On our state this is **3 times slower**: 124 ms per energy against 42. The state updates its matrices along rows in their usual order, and the compact form reorders them. Not kept.
3. **Skip repeated rows but keep the order.** The values were the same in every bit. 16.3 to 16.9 ms per energy against 16.8 to 20.9, because the state already recognises repeats. Not kept.
4. **Remember rows across sampler calls.** Only 9% (first sampler) and 15% (second) of the proposed rows had been seen before. Not worth a cache.

**Decision.** The gate is missed, so there is no further pull request. The hours go to the state's code, and a faster state is the way to a faster pair.

**Still open.** For a state whose cost per row is constant, counting rows suggests 1.3 times for a whole pair if the second estimator skips padding, and 1.5 times if both do. I didn't measure such a state. Any version must time both ways first, because it can also be 3 times slower.

**Later the same night.** A whole 120+120 pair with pull request 22 and nothing else running took 5.5 h (2.6 and 2.9 h), where the short timings of 118+118 projected 7.4 h. The shares above stand, but take the projected hours as upper estimates: the state's code is faster on the later, equilibrated samples or the machine was quicker then. I didn't separate the two.
