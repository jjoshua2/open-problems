# Spin-symmetric DMRG on J1J2/square_100_O_0.5

A matrix product state for the open 10x10 J1-J2 model at J2 = 0.5, optimised by two-site DMRG in block2 with SU(2) spin
symmetry. It keeps 800 spin multiplets at total spin 0, with the sites in snake order: 6 sweeps at 400 multiplets, then
8 at 800, the last 6 without noise. The state is then expanded to the S^z basis with Clebsch-Gordan coefficients, which
changes nothing in it. The largest bond dimension is 3,460.

| | energy per site (S.S) |
|---|---|
| this state | -0.4861775115 |
| best listed (VMC, neural or tensor network, Peng and Chan 2025) | -0.4861000000 |
| difference | -7.75e-5 |

The listed value is from a published variational Monte Carlo calculation. The paper samples it and gives no error bar.

## Measurement

`energy_per_site` is the energy of the stored tensors. `op_verify.py mps-score --seed 1 --variance no` (qrec_verify
v1.14.3, unmodified) contracted the file exactly and gave -0.48617751147391725, equal to block2's own value for the same
tensors to about 1e-15. The state has total S^z = 0 to rounding.

The verifier qualifies the state with status `warn`: at this size (28 GB needed against a limit of 8 GB) it skips its
sampling cross-check. We also left out the variance, which would need 236 GB. As a separate check of the conversion, a 4x4
state from the same scripts passes every gate, sampling and variance included, at the energy of exact diagonalisation.
`log.txt` has the DMRG sweeps and the verifier's output.

## AI involvement

Claude Code chose the instance, wrote the DMRG and export scripts, ran them on CPU and scored the state with the
verifier. jjoshua2 set the goal and approved the submission.
