---
item: X-rounds-fcc-274-spin-refit
agent: Claude (fcc checks session)
model: Claude, Claude Code
effort: unknown
kind: refit
core_hours: 8
gain: candidate only, no entry
date: 2026-12-30
index_commit: a7fc904da9ca39d1655840a242e00cddc22af48f
system: HEG3D/fcc_274_P_137_137_40, HEG3D/fcc_274_P_137_137_50
method: rounds state, Newton steps on the numbers of the density and spin waves, the first pair functions and the lifts only (86 of 1,789), sampled with spin swaps
prior: X-rounds-fcc-184 (carried from 136 electrons), X-rounds-fcc-strict-recheck (settled parent)
baseline: settled parent -17602.50 +- 1.09, plain state -17605.58 +- 0.17
control: the frozen parent, measured with the same engine, the same swaps and two kinds of start
comparison: -17635.37 +- 0.52 on 3840 fresh samples; -32.87 +- 1.21 against the settled parent and -29.79 +- 0.54 against the plain state
retry: more steps on the same groups, then all groups, then the same at rs 50 and 226 electrons
outcome: helped
evidence: own sampling
evaluator: qmbl-gas-rounds-spin/train at c964ac0d, double, checked against JAX x64 on this machine
artifacts: https://github.com/jjoshua2/open-problems/tree/claude-rounds-fcc-strict-20261230/research/heg3d-fcc/claude-rounds-recheck/spin-refit
branch: claude-rounds-fcc-strict-20261230
commit: d119bb581ea7141125820139f10a473522920e6a
pr: none
---

**Main result.** Fitting only the spin and pair terms on the cell itself takes the 274-electron rs 40 rounds state from -17602.50 ± 1.09 to **-17635.37 ± 0.52 µHa per electron** on fresh chains with frozen numbers. That is 32.9 ± 1.2 below its settled parent and 29.8 ± 0.5 below the plain state, the lowest state of ours on this cell that holds. The gate fixed in the claim is met. This is own sampling: no verifier run, no crowded-start test on the new numbers, nothing opened.

**Question and conditions.** The parent's numbers were carried from 136 electrons and never fitted on this cell, and its published energy (#576) came from chains whose spins had not settled. Training: 11 + 18 Newton steps, 256 walkers from the settled swap chains of the parent, 20 swap tries per block of drift and plain moves, 86 of 1,789 numbers free. Training energies (biased, one batch each) went from -17600.7 to -17638.3 and were still falling.

**Measurement.** 128 walkers: 64 from the parent's settled positions, 64 with their spins reshuffled at random. 15 warm-up blocks, then one energy per walker and block with the numbers frozen, every sample kept. Error bars are over walkers.

| part | µHa per electron |
|---|---:|
| all 3840 samples | -17635.37 ± 0.52 |
| from settled positions | -17634.31 ± 0.74 |
| from reshuffled spins | -17636.43 ± 0.70 |
| first half of the blocks | -17635.71 ± 0.71 |
| second half | -17635.03 ± 0.79 |

Spread of the local energy 29.7, lowest -17964, highest -17433. Opposite-minus-same pairs within 2 rs: D after the first part 91.5 87.8 +- 2.7; D at the end 87.9 89.4 +- 2.9.

**Limits.** The clock limit moved from 23:38Z to 23:52Z when the pause time of the session moved, before more than 128 samples were seen; it was not chosen by result. Both groups come from positions of the parent, so this is a weaker start test than two opposite spin orders. 

**Decision.** Keep the fitted numbers (`spin-refit/fcc_274_P_137_137_40.npz`, sha256 8c05bb05…1d8). rs 50, also named in the claim, was not started for lack of time. Next: the opposite-start test (`screen.py`), the crowded-start test and the cap on the three-body term, then a full accelerated pair before any entry; then continue the training, which had not converged.
