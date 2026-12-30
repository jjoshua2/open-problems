# Transfer of a local charge correction across Hubbard fillings

This test freezes the [28+28 U=8 half step](https://github.com/jjoshua2/open-problems/blob/645d369c94a317e85774b6e973e240697d4b416e/research/retained-direction-large/diag-8.json) and multiplies [#421](https://github.com/quantum-many-body-leaderboard/open-problems/pull/421) by 0.987901654179859 + 0.001717528353889462 times the number of empty sites with no doubly occupied nearest neighbor. The test cell has 25+25 particles on the periodic 8×8 square. Energies are per site with t = 1, U = 8. The training parent comes from [8b175115](https://github.com/jjoshua2/open-problems/tree/8b17511536f6d3f80138b5914a6e3f09a008c558/research/hubbard-paired-response/8x8_25_8).

We also fit that single term on the new cell and fit all ten local charge and spin terms using three projected updates. The penalty for displacement is 0.5. Every fitted response is a half step. Retain keeps the previous direction and reset discards it. Variance uses retained directions with an added 0.05 times the squared residual at the parent energy. The fitting and held-out populations are disjoint.

## Fresh estimates

Shifts in millionths per site. Negative is better. A and B are the two independent checks. Pooled errors delete whole chains. The paired diagnostic uses Hermiticity to evaluate the cross term using the parent energy. The direct column uses the unmodified ratio estimator. Both include every draw.

| Response | Paired A | Paired B | Paired pooled | Direct pooled | Highest shift after deleting one chain |
|---|---|---|---|---|---|
| frozen | +2.73 ± 0.82 | +4.09 ± 0.97 | +3.41 ± 0.64 | +8.85 ± 4.47 | +3.57 |
| single | -0.04 ± 0.03 | -0.09 ± 0.03 | -0.07 ± 0.02 | -0.25 ± 0.15 | -0.06 |
| retain | -6.34 ± 1.36 | -2.08 ± 1.40 | -4.21 ± 1.00 | -2.32 ± 5.12 | -3.94 |
| reset | -6.36 ± 1.35 | -2.06 ± 1.38 | -4.21 ± 0.98 | -2.19 ± 5.17 | -3.93 |
| variance | -6.05 ± 1.56 | -1.77 ± 1.52 | -3.91 ± 1.11 | -0.46 ± 5.63 | -3.62 |

Matched parent -0.91653475 ± 0.00011283. Queued value −0.916452 ± 0.000077, listed as a short run. Retained minus reset in the ten-channel fit was +0.00 ± 0.05 millionths per site. No card or entry changes.

## Reproduction

Run these commands from this folder in a disposable copy with the original spin folder one level above. The host loads its BLAS library from the NumPy wheel. The run uses g++ 14 and Python 3.12. Each sample is separated by two sweeps.

~~~bash
set -euo pipefail
bash setup.sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=8 OMP_WAIT_POLICY=PASSIVE
python draw.py 8 46125 32 256 160
bash run.sh
python report.py
~~~

The [setup](setup.log) compares all 48 archived amplitudes and both local-energy paths. [Signed hop replay](hops.py) independently reconstructs the hopping signs from occupied sites between the endpoints, computes fresh host-amplitude ratios and checks every diagonal action. The [test log](tests.log) includes the largest parent-energy outlier on each seed. [Frozen coefficients](fit25.json), [estimates and influence diagnostics](result25.json) and [chain totals](chains25.npz) are provided. The array contains means by seed, chain, half, response, then parent energy, weight, raw numerator, Hermitian numerator and squared Hamiltonian image.

**Decision.** The isolated correction that helped at 28+28 raises energy at 25+25. Both seeds agree on that sign. The fitted single-term slope nearly vanished and changed sign. The ten-term fit passed the paired screen with 96 chains, but its direct estimate overlaps zero. Its largest squared influence shares are 7.58% and 7.68%. The historical direction made no measurable difference. The direct retained energy −0.91653707 ± 0.00011274 is only 0.62 combined standard errors below the provisional queue. Do not submit. Test a filling-dependent slope against the reset fit on a third independent filling before assuming a universal local correction.
