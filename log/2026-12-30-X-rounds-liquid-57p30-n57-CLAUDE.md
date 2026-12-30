---
item: X-rounds-liquid-57p30
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: refit
core_hours: 7
gain: 0.004%
date: 2026-12-30
index_commit: 77418e5a8e320c5f77ce1bb0e4ea6f9427cde27b
system: HEG2D/square_57_P_57_0_30, HEG2D/square_37_P_37_0_75
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, 57 electrons carried from rs 20, 37 electrons from 21 electrons at rs 75
prior: X-rounds-liquid-57-69, X-rounds-liquid-69, X-polarized-large-2d, X-polarized-57-69-rs40
baseline: #409, -31946.86 +- 0.12
control: passed on 20 configurations, the compiled code equals the packaged state
comparison: -1.2 +- 0.2 uHa per electron against #409 (57 electrons only, 37 has its own log)
retry: not with more steps of this form. The gain over iterated backflow falls from 22 at rs 5 to this at rs 30
outcome: helped
evidence: accelerated
evaluator: accelerated: samplers, statistics and gates of research 2.9.1 (0cc9696) with the compiled kernel of qmbl-gas-rounds at 63ac82ad (strict double) for log psi and the local energy
artifacts: https://github.com/jjoshua2/open-problems/tree/196d4750d9c4f14b810b3eae6bc7e917e38ab1cd/research/heg2d-ladder/claude-rounds-liquid/square_57_P_57_0_30
branch: claude-heg2d-refits-20261223
commit: 196d4750d9c4f14b810b3eae6bc7e917e38ab1cd
pr: none
---

**Question.** The rounds liquid, with joint motion of two electrons, beats iterated backflow at 57 electrons and rs 5 to 20. Does it still at rs 30? Energies in uHa per electron.

**Run.** Start: our state of the same form for this cell at rs 20, carried by the scaling rules. 40 curvature-scaled steps with 2,048 walkers, 13 minutes on 4 CPU cores.

| Sampler, seed, burn, chains | Requested / completed | Estimate ± SE | Gates and warnings |
|---|---|---|---|
| own, along the drift, 512 walkers | 65,536 / 65,536 | -31947.58 ± 0.16 | screen, 3.7 standard errors below #409, passed the claim's gate of 3 |
| first (all electrons), 77301, 3,400 moves, 128 | 65,536 / 65,536 | -31947.95 ± 0.20 | qualified; warnings: rhat 1.0130 |
| second (one electron), 77302, 114,000 moves, 128 | 65,536 / 65,536 | -31948.16 ± 0.22 | qualified; warnings: rhat 1.0129 |

Mean of the pair **-31948.04 ± 0.15**, 0.7 standard errors apart. The gain over #409 is 6.2 combined standard errors and small. Our own sample lies 0.46 above the pair, 2.1 standard errors, so the true gain may be nearer 1.0; the pair alone gives the entry's value.

**Kernel check:** `compare-evaluators` of the research verifier (research 2.10.0) on 16 recorded samples of the runs and 4 squeezed clusters: log|psi| within 2e-11, every sign, kinetic energy within 2e-12 Ha.

**Crowded starts:** the shared verifier's check, run on samples of the first run. 107 of 128 squeezed clusters dissolve, the other 21 stay at log|psi| -366 or less against -339 ± 3, so they carry no weight.

**Decision.** Kept as a new entry for the next batch. #409 stays open. The unchanged scorer was not run.
