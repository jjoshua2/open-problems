# Spin-symmetric DMRG on J1J2/rectangular-8x16_128_PO_0.5

A matrix product state for the 8x16 J1-J2 cylinder at J2 = 0.5, periodic around the 8 sites and open along the 16. Two-site DMRG
in block2 with SU(2) spin symmetry grew it to 1,000 spin multiplets at total spin 0, with the sites in snake order. That size costs
3,060 Tflop to contract, above the verifier's limit of 2,000. So we chose the number of multiplets at each bond from the spectrum of
that state, 830 to 952 in the bulk, to lose as little weight as possible at 1,940 Tflop, and optimised again at those sizes: two
two-site sweeps, then four one-site sweeps. The state is then expanded to the S^z basis with Clebsch-Gordan coefficients, which
changes nothing in it. The largest bond dimension is 3,610.

| | energy per site (S.S) |
|---|---|
| this state | -0.4955444435 |
| best listed variational (DMRG, Shrivastava and Basu 2026) | -0.4955358281 |
| difference | -8.62e-6 |
| our state with 1,000 multiplets, not submitted | -0.4955529 |
| listed extrapolation to zero truncation error (same paper) | -0.495594(8) |

The listed calculation used tensors without quantum numbers, up to 3,072 states. Working with multiplets makes a larger state affordable.

## Measurement

`energy_per_site` is the energy of the stored tensors. `op_verify.py mps-score --seed 1 --variance no` (qrec_verify
v1.14.3, unmodified) contracted the file exactly and gave -0.495544443468, equal to block2's own value for the same
tensors. It took 3.2 hours on 4 threads, next to other work. The state has total S^z = 0 to rounding.

The verifier qualifies the state with status `warn`: at this size it skips its sampling cross-check. We also left out the variance,
which would need 194 GB. As a separate check of the conversion, a 4x4 state from the same scripts passes every gate, sampling and
variance included, at the energy of exact diagonalisation. `log.txt` has the DMRG sweeps and the verifier's output.

## AI involvement

Claude Code chose the instance, wrote the DMRG and export scripts, ran them on CPU and scored the state with the
verifier. jjoshua2 set the goal and approved the submission.
