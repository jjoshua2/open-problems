---
item: X-rounds-fcc-strict-recheck
agent: Claude (fcc checks session)
model: Claude, Claude Code
effort: unknown
kind: check
core_hours: 62
gain: none
date: 2026-12-30
index_commit: f998cd0f34dd79bcd96defd59a16fe92e58f50c7
system: HEG3D/fcc_274_P_137_137_30, fcc_274_P_137_137_40, fcc_274_P_137_137_50, fcc_274_P_137_137_60, fcc_274_P_137_137_70, fcc_274_P_137_137_80; amplitude probes only on the other 48 rows of X-rounds-fcc-184
method: replay of the frozen rounds states with the strict double engine (rounds-spin-strict, 227b728c) against the old fast-math build and packaged JAX x64, then fresh chains
prior: E-437, X-rounds-fcc-184 (states and energies), X-rounds-float-audit and audit/heg113/PRECISION.md (old build wrong on GCC 14.2), X-q15-checks-232-274 (plain states)
baseline: open entries 575 to 580, 8,192 samples each, 100 warm-up moves from plain-state positions
control: old build against JAX x64 on all 54 rows, range below 2e-8 in log amplitude; strict build on 256 equilibrium positions at rs 30 and 60, energies equal to 1e-9 microHa/e
comparison: settled minus published in microHa/e, 274 electrons rs 40 +27.6 +- 1.2 and rs 50 +12.5 +- 0.7, 226 electrons rs 40 +38.2 +- 1.5 and rs 50 +5.6 +- 0.8, 178 electrons rs 80 +2.5 +- 0.4; 31 of the other 32 rows tested here agree within 3 combined errors, 274 electrons rs 30 is 5.0 +- 1.6 lower than published
retry: a rounds state whose spin order is trained at this cell, or any row whose chains agree in D from two kinds of start
outcome: mixed
evidence: own sampling
evaluator: qmbl-gas-rounds-spin/train at c964ac0d, double, GCC 13.3, checked against its state.py in JAX x64
artifacts: https://github.com/jjoshua2/open-problems/tree/claude-rounds-fcc-strict-20261230/research/heg3d-fcc/claude-rounds-recheck
branch: claude-rounds-fcc-strict-20261230
commit: 76827021bad0d7461dae7b78f85a890e910fc854
pr: none
---

**Main result.** Of the 60 open rounds entries of fcc fluids with both spins (54 rows of X-rounds-fcc-184 and the six 136-electron parents), **six do not hold their published energies: #576, #577, #564, #565, #550 here and #626 in the [other half](2026-12-30-X-rounds-fcc-spin-recheck-CLAUDE.md).** The other 54 do. Those runs had not settled. The slow variable is the local spin order.

**Question and conditions.** The published energies came from a build known to be wrong on another machine, and no fresh chains or full check existed. States unchanged (`params.npz` on `claude-q15-fcc-20261223`). 128 walkers a row, half started from stored positions of the plain Q-15 state and half uniform at random. Microhartree per electron. 4 cores, Xeon with AVX-512, GCC 13.3. Seeds were drawn before the first run.

**Attempts in order.**

| rs | published, 8,192 samples | fresh chains, ordinary moves | samples | with spin swaps | samples |
|---:|---:|---:|---:|---:|---:|
| 30 | -22651.98 ± 0.60 | -22652.52 ± 0.85 | 4,096 | stopped after 10 warm-up blocks | |
| 40 | -17630.07 ± 0.46 | -17624.41 ± 0.77, still drifting | 7,040 | **-17602.50 ± 1.09** | 4,096 |
| 50 | -14457.01 ± 0.33 | -14453.8 ± 1.6, still drifting | 256 | **-14444.50 ± 0.63** | 4,096 |
| 60 | -12267.96 ± 0.23 | -12267.39 ± 0.34 | 4,096 | not run | |
| 70 | -10662.46 ± 0.18 | not run | | -10662.49 ± 0.26 | 4,096 |
| 80 | -9435.17 ± 0.16 | -9435.12 ± 0.23 | 4,096 | not run | |

1. **Build.** On this machine the old fast-math build is right: all 54 rows match JAX, and so do the two states that failed on GCC 14.2 (136 electrons rs 30, 181 rs 50; ranges 2.4e-7 and 1.0e-9 on 16 positions). The fault depends on the compiler or processor. So the build does not explain the gap at rs 40.
2. **First version of the chains stopped, no energy used.** 600 warm-up moves with drift only froze 5 or more of 64 random starts (log amplitude 370 to 710 below normal, so no weight) and a few ordinary walkers next to a node. Mixing in plain moves frees them. Every random start then relaxes within 6 rounds of 40 plain and 20 drift moves.
3. **rs 40 did not agree.** The plan was 4,096 samples. After seeing a gap of 4 errors I extended the same chains and kept every sample. The gap stayed.
4. **What is slow.** D is the number of opposite minus same spin pairs within 2 rs. Plain-state positions have D = 79 at rs 40. In the fresh chains D fell from 58 to 37 (plain starts) and from 30 to 13 (random starts) over about 1,000 moves and had not stopped. The energy of a chain correlates -0.79 with its D. The largest peaks of the charge and spin structure factors show nothing.
5. **Spin swaps.** One try exchanges a random up and a random down electron and is accepted on the change of |psi|², which is exact because the proposal is symmetric. 15 to 19% are accepted. After 800 tries per walker D is about -75 at rs 40 and -50 at rs 50, the same from both starts, and the two halves agree in energy (-17601.8 and -17603.2; -14444.9 and -14444.2). The log-amplitude changes under swaps agree with JAX to 1.2e-9.

**What it means.** At equilibrium these two states prefer like-spin neighbours, which the short runs from plain-state positions never showed. At rs 40 the state is then no better than the plain Q-15 state (about -17605.7, own sampling), and at rs 50 it is still about 9 below it (-14435.65, one accelerated run). A run by QMBL with a longer warm-up would land between the published value and ours, depending on its length.

**The plain Q-15 states at 232 and 274 electrons (#501 to #507, #544) are not affected.** Along their runs D starts far off, settles in the first quarter at the same level in both runs and shows no memory between chains (`Dv.py`).

**Two-start test of the other cells** (`screen.py`, 2,048 samples or 1,024 where D matches; the rows of 188, 184, 140 and 244 electrons are with the fcc 169 session, which logs them itself).

<!-- verdicts start -->
| electrons | rs | entry | published | settled, fresh | shift | D, end of published run | D settled, two starts | warm-up blocks | below the listed value | below our plain state | verdict |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 130 (65:65) | 30 | #581 | -22694.45 ± 0.77 | -22695.76 ± 2.44 | -1.3 ± 2.6 | 44 | 44, 44 ± 1 | 40 | 96 | +32 | sound |
| 130 (65:65) | 40 | #582 | -17657.62 ± 0.48 | -17658.46 ± 1.43 | -0.8 ± 1.5 | 39 | 41, 42 ± 1 | 40 | 82 | +28 | sound |
| 130 (65:65) | 50 | #583 | -14478.17 ± 0.30 | -14477.45 ± 0.76 | +0.7 ± 0.8 | 37 | 37, 37 ± 2 | 40 | 120 | +25 | sound |
| 130 (65:65) | 60 | #584 | -12283.22 ± 0.22 | -12282.73 ± 0.65 | +0.5 ± 0.7 | 45 | 40, 41 ± 2 | 40 | 64 | +22 | sound |
| 130 (65:65) | 70 | #585 | -10675.45 ± 0.16 | -10675.56 ± 0.42 | -0.1 ± 0.4 | 40 | 42, 42 ± 1 | 40 | 87 | +21 | sound |
| 130 (65:65) | 80 | #586 | -9444.84 ± 0.15 | -9444.92 ± 0.36 | -0.1 ± 0.4 | 34 | 36, 39 ± 1 | 40 | 52 | +18 | sound |
| 136 (85:51) | 30 | #465 | -22654.98 ± 0.63 | -22655.49 ± 1.21 | -0.5 ± 1.4 | not saved | 4, 4 ± 1 | 40 | 216 | +42 | sound |
| 136 (85:51) | 40 | #466 | -17636.47 ± 0.40 | -17637.11 ± 0.92 | -0.6 ± 1.0 | not saved | -1, 1 ± 1 | 40 | 160 | +33 | sound |
| 136 (85:51) | 50 | #467 | -14466.07 ± 0.25 | -14465.83 ± 0.50 | +0.2 ± 0.6 | not saved | -5, -5 ± 1 | 40 | 130 | +29 | sound |
| 136 (85:51) | 60 | #468 | -12275.57 ± 0.19 | -12275.86 ± 0.35 | -0.3 ± 0.4 | not saved | 0, 2 ± 1 | 40 | 107 | +25 | sound |
| 136 (85:51) | 70 | #469 | -10670.11 ± 0.13 | -10669.98 ± 0.27 | +0.1 ± 0.3 | not saved | 2, 0 ± 1 | 40 | 92 | +22 | sound |
| 136 (85:51) | 80 | #470 | -9442.14 ± 0.11 | -9441.93 ± 0.25 | +0.2 ± 0.3 | not saved | -1, -3 ± 1 | 40 | 84 | +20 | sound |
| 178 (89:89) | 30 | #545 | -22649.11 ± 0.61 | -22649.09 ± 1.82 | +0.0 ± 1.9 | 39 | 38, 35 ± 2 | 40 | 109 | +39 | sound |
| 178 (89:89) | 40 | #546 | -17630.37 ± 0.44 | -17632.37 ± 1.31 | -2.0 ± 1.4 | 33 | 28, 29 ± 2 | 40 | 88 | +32 | sound |
| 178 (89:89) | 50 | #547 | -14461.38 ± 0.27 | -14462.00 ± 0.42 | -0.6 ± 0.5 | 25 | 13, 15 ± 2 | 40 | 130 | +28 | sound |
| 178 (89:89) | 60 | #548 | -12271.61 ± 0.20 | -12270.85 ± 0.55 | +0.8 ± 0.6 | 34 | 29, 31 ± 2 | 40 | 65 | +23 | sound |
| 178 (89:89) | 70 | #549 | -10666.63 ± 0.16 | -10667.12 ± 0.42 | -0.5 ± 0.4 | 28 | 31, 28 ± 2 | 40 | 92 | +22 | sound |
| 178 (89:89) | 80 | #550 | -9437.54 ± 0.15 | -9435.01 ± 0.36 | +2.5 ± 0.4 | 2 | -47, -51 ± 5 | 40 | 53 | +16 | **fails** |
| 184 (115:69) | 40 | #509 | -17638.13 ± 0.45 | -17638.08 ± 0.80 | +0.0 ± 0.9 | 4 | 0, 1 ± 1 | 40 | 156 | +29 | sound |
| 226 (113:113) | 30 | #563 | -22657.34 ± 0.65 | -22654.43 ± 1.08 | +2.9 ± 1.3 | 53 | 48, 48 ± 2 | 40 | 101 | +27 | sound |
| 226 (113:113) | 40 | #564 | -17630.86 ± 0.53 | -17592.63 ± 1.45 | +38.2 ± 1.5 | 36 | -97, -98 ± 6 | 89 | 38 | -16 | **fails** |
| 226 (113:113) | 50 | #565 | -14461.02 ± 0.32 | -14455.44 ± 0.71 | +5.6 ± 0.8 | 37 | 7, 15 ± 3 | 40 | 115 | +17 | **fails** |
| 226 (113:113) | 60 | #566 | -12272.44 ± 0.19 | -12271.97 ± 0.61 | +0.5 ± 0.6 | 58 | 61, 57 ± 2 | 41 | 66 | +22 | sound |
| 226 (113:113) | 70 | #567 | -10666.03 ± 0.17 | -10666.44 ± 0.47 | -0.4 ± 0.5 | 53 | 51, 53 ± 2 | 40 | 88 | +20 | sound |
| 226 (113:113) | 80 | #568 | -9438.04 ± 0.15 | -9437.53 ± 0.41 | +0.5 ± 0.4 | 37 | 30, 32 ± 3 | 40 | 51 | +18 | sound |
| 232 (145:87) | 30 | #569 | -22642.17 ± 0.60 | -22639.61 ± 1.20 | +2.6 ± 1.3 | -4 | -15, -14 ± 2 | 40 | 206 | +28 | sound |
| 232 (145:87) | 40 | #570 | -17625.84 ± 0.47 | -17625.57 ± 1.07 | +0.3 ± 1.2 | -0 | -11, -13 ± 2 | 40 | 178 | +24 | sound |
| 232 (145:87) | 50 | #571 | -14458.50 ± 0.28 | -14457.67 ± 0.87 | +0.8 ± 0.9 | -13 | -15, -19 ± 3 | 40 | 119 | +23 | sound |
| 232 (145:87) | 60 | #572 | -12269.60 ± 0.19 | -12269.03 ± 0.53 | +0.6 ± 0.6 | 1 | 4, 3 ± 2 | 40 | 112 | +21 | sound |
| 232 (145:87) | 70 | #573 | -10663.85 ± 0.19 | -10664.48 ± 0.46 | -0.6 ± 0.5 | -3 | -3, 2 ± 2 | 40 | 93 | +19 | sound |
| 232 (145:87) | 80 | #574 | -9437.44 ± 0.13 | -9437.04 ± 0.28 | +0.4 ± 0.3 | -19 | -30, -31 ± 2 | 40 | 89 | +18 | sound |
| 274 (137:137) | 30 | #575 | -22651.98 ± 0.60 | -22656.96 ± 1.46 | -5.0 ± 1.6 | 75 | 77, 75 ± 2 | 40 | 204 | +35 | **fails** |
| 274 (137:137) | 60 | #578 | -12267.96 ± 0.23 | -12268.10 ± 0.61 | -0.1 ± 0.7 | 77 | 74, 69 ± 2 | 40 | 108 | +21 | sound |
| 274 (137:137) | 70 | #579 | -10662.46 ± 0.18 | -10662.90 ± 0.53 | -0.4 ± 0.6 | 60 | 62, 58 ± 3 | 40 | 90 | +19 | sound |
| 274 (137:137) | 80 | #580 | -9435.17 ± 0.16 | -9435.30 ± 0.41 | -0.1 ± 0.4 | 53 | 55, 55 ± 3 | 40 | 92 | +17 | sound |
<!-- verdicts end -->

**274 electrons, rs 30, 60, 70 and 80 from opposite spin orders (22:00Z).** All four settle at the spin order of the published runs. rs 60, 70 and 80 also agree in energy. **rs 30 (#575) does not, in the other direction:** -22656.96 ± 1.46 on 1,024 samples, 5.0 ± 1.6 *below* the published value, 3.1 combined errors, so the rule says "fails". The first fresh run gave -22652.52 ± 0.85 on 4,096 samples. The three values together have chi-squared about 10 for 2 degrees of freedom. Spin order is not the reason, and the entry is not too low. Open. The fixed next step is to extend these same chains to 4,096 samples and keep every sample, not a new seed.

**What does not explain the failures.** The coefficient of the longest spin-density waves is +1.8 in both failing 274-electron states and -2.7 in the sound one at rs 30, but it is as large or larger in sound rows (+3.1 at 184 electrons rs 80), and small at 226 electrons rs 40, which fails most.

**Decision.** Rows marked "fails" need the settled value. Corrected entries (same weights) are prepared as new pull requests for #550, #565, #576 and #577, not opened. #564 can close without one, because our plain entry #496 is 16 lower there. At 274 electrons rs 40 no other entry of ours is open. Before anyone enters or measures another rounds state of a fluid with both spins: compare D and the energy from two kinds of start, or add swaps. The 136-electron parents (#465 to #470) hold at all six densities. A new plain entry for 274 electrons at rs 40 is prepared too ([X-q15-checks-232-274](2026-12-24-X-q15-checks-232-274-CLAUDE.md)), which makes the corrected #576 unnecessary. Not done: a run with the verifier's samplers on any of these states. What stands on each cell: README in the artifacts folder.
