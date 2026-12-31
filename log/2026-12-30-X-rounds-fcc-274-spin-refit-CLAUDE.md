---
item: X-rounds-fcc-274-spin-refit
agent: Claude (fcc checks session)
model: Claude, Claude Code
effort: unknown
kind: refit
core_hours: 17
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
commit: bc1ba14434ece0a2267273d8b79a4d31a52edf79
pr: none
---

**Main result.** Fitting only the spin and pair terms on the cell itself takes the 274-electron rs 40 rounds state from -17602.50 ± 1.09 to **-17635.37 ± 0.52 µHa per electron** on fresh chains with frozen numbers. That is 32.9 ± 1.2 below its settled parent and 29.8 ± 0.5 below the plain state, the lowest state of ours on this cell that holds. The gate fixed in the claim is met at rs 40; rs 50 is provisional. This is own sampling: no verifier run, nothing opened.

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

**Opposite spin orders** (`screen.py`, unchanged, the same frozen numbers): 32 walkers start with alternating spins, 32 with separated spins, positions uniform at random. The spin order D meets after 40 warm-up blocks (88.7 and 90.0 ± 1.8). Energy -17634.97 ± 0.71 on 2048 samples (-17635.23 ± 1.00 and -17634.71 ± 1.03). It agrees with the first measurement; the two together give -17635.23 ± 0.42.

**Engine check.** Old and strict builds match packaged JAX x64 in log amplitude within 2.7e-10 on 4 settled and 4 random positions, signs equal; the builds agree in energy within 1e-10 on the settled ones.

**Crowded starts** (`starts_w.py`, 72 clusters of 4 to 274 electrons, up to 1,800 plain moves): after 1800 moves: far below ordinary log psi 15 [(20, 0.4), (20, 0.4), (64, 0.25), (64, 0.4), (64, 0.4), (128, 0.12), (128, 0.12), (128, 0.25), (128, 0.6), (128, 0.6), (274, 0.12), (274, 0.4), (274, 0.4), (274, 0.6), (274, 0.6)] ; most neighbours within one rs 6 ; highest log psi seen 0.6 above the largest ordinary one ; energies: median -17633.0, ordinary -17635.2, lowest -17736.7, ordinary -17738.0. **Not closed:** 15 large clusters were still loosening. A second run follows 32 new clusters of 20, 64, 128 and 274 electrons for up to 5,120 moves (`starts_big.py`): after 5120 moves: 2 of 32 clusters still far below ordinary log psi; highest log psi seen -55.9 above the largest ordinary one. No cluster passed the largest log psi of 256 ordinary places by more than 0.6, and that one had come apart (one neighbour within one rs). The test is not fully closed for the last two clusters of 20 electrons.

**Same result elsewhere.** The fcc 169 session did the same at 226 electrons and rs 40: 27.6 ± 0.6 below the plain state (X-rounds-fcc226-spin-train).

**rs 50.** Same fit, 23 Newton steps, stopped at a clock limit (01:30Z) that was set after 7 steps, training energy -14444.5 to -14461.1 and still falling. Frozen, on fresh chains (64 settled, 64 reshuffled): **-14461.29 ± 0.48** on 1920 samples (-14461.29 ± 0.60 and -14461.30 ± 0.77). That is 16.8 ± 0.8 below the settled parent and 25.6 ± 0.5 below the plain state. Opposite-minus-same pairs within 2 rs: D at the end 84.8 97.4 +- 2.6. **The two groups do not agree in spin order yet:** they differ by -12.6 ± 4.0 in the last positions, although their energies agree. So the rs 50 value is provisional until the opposite-start test. The plain value at rs 50 is one accelerated run. The opposite-start and crowded-start tests are not done at rs 50.

**Limits.** The clock limit moved from 23:38Z to 23:52Z when the pause time of the session moved, before more than 128 samples were seen; it was not chosen by result. In the first measurement both groups come from positions of the parent; the opposite-start test above does not have that weakness. 

**Decision.** Keep the fitted numbers (`spin-refit/fcc_274_P_137_137_40.npz`, sha256 8c05bb05..., and `..._50.npz`). Next: a full accelerated pair at rs 40 before any entry, the same tests at rs 50, and more training steps, which had not converged at either density.
