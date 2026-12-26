# Spin-symmetric DMRG on J1J2/square_100_O_0.2

A matrix product state for the open 10x10 J1-J2 model at J2 = 0.2, optimised by DMRG in block2 with SU(2) spin symmetry, at total spin 0,
with the sites in snake order. We continued the state of our earlier entry,
[#474](https://github.com/quantum-many-body-leaderboard/open-problems/pull/474) (800 multiplets), to 1,100, which is above the verifier's limit
of 2,000 Tflop. Then we chose the number of multiplets at each bond from the spectrum of that state, 829 to 900 in the bulk, to lose
as little weight as possible at 1,951 Tflop, and optimised again at those sizes. The state is then expanded to the S^z basis with
Clebsch-Gordan coefficients, which changes nothing in it. The largest bond dimension is 3,784.

| | energy per site (S.S) |
|---|---|
| this state | -0.5653784881 |
| our earlier entry #474, 800 multiplets at every bond | -0.5653534217 |
| best listed (DMRG, yiannosste) | -0.5651904701 |
| difference from the best listed | -1.88e-4 |
| our state with 1,100 multiplets, not submitted | -0.5654646 |

This entry improves on #474, which uses the same method, by 2.5e-5 per site.

yiannosste's entry uses the same method with 600 multiplets. The gain here comes from keeping more of them.

## Measurement

`energy_per_site` is the energy of the stored tensors. `op_verify.py mps-score --seed 1 --variance no` (qrec_verify
v1.14.3, unmodified) contracted the file exactly and gave -0.565378488080, equal to block2's own value for the same
tensors. It took 1.2 hours on 4 threads. The state has total S^z = 0 to rounding.

The verifier qualifies the state with status `warn`: at this size it skips its sampling cross-check. We also left out the variance,
which would need 267 GB. As a separate check of the conversion, a 4x4 state from the same scripts passes every gate, sampling and
variance included, at the energy of exact diagonalisation. `log.txt` has the DMRG sweeps and the verifier's output.

## AI involvement

Claude Code chose the instance, wrote the DMRG and export scripts, ran them on CPU and scored the state with the
verifier. jjoshua2 set the goal and approved the submission.
