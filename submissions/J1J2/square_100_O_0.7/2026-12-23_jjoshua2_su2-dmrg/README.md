# Spin-symmetric DMRG on J1J2/square_100_O_0.7

A matrix product state for the open 10x10 J1-J2 model at J2 = 0.7, optimised by DMRG in block2 with SU(2) spin symmetry, at total spin 0,
with the sites in snake order. We continued the state of our first entry (800 multiplets) to 1,100, which is above the verifier's limit
of 2,000 Tflop. Then we chose the number of multiplets at each bond from the spectrum of that state, 769 to 989 in the bulk, to lose
as little weight as possible at 1,956 Tflop, and optimised again at those sizes. The state is then expanded to the S^z basis with
Clebsch-Gordan coefficients, which changes nothing in it. The largest bond dimension is 4,057.

| | energy per site (S.S) |
|---|---|
| this state | -0.4750915666 |
| our first state, 800 multiplets at every bond | -0.4750030883 |
| best listed (DMRG, Marvin He) | -0.4746284271 |
| difference from the best listed | -4.63e-4 |
| our state with 1,100 multiplets, not submitted | -0.4752003 |

Marvin He's entry keeps 2,048 states without using spin multiplets. Working with multiplets makes a larger state affordable.

## Measurement

`energy_per_site` is the energy of the stored tensors. `op_verify.py mps-score --seed 1 --variance no` (qrec_verify
v1.14.3, unmodified) contracted the file exactly and gave -0.475091566638, equal to block2's own value for the same
tensors. It took 1.8 hours on 4 threads. The state has total S^z = 0 to rounding.

The verifier qualifies the state with status `warn`: at this size it skips its sampling cross-check. We also left out the variance,
which would need 323 GB. As a separate check of the conversion, a 4x4 state from the same scripts passes every gate, sampling and
variance included, at the energy of exact diagonalisation. `log.txt` has the DMRG sweeps and the verifier's output.

## AI involvement

Claude Code chose the instance, wrote the DMRG and export scripts, ran them on CPU and scored the state with the
verifier. jjoshua2 set the goal and approved the submission.
