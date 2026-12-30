# Spin-symmetric DMRG on J1J2/square_100_O_0.7

A matrix product state for the open 10x10 J1-J2 model at J2 = 0.7, optimised by DMRG in block2 with SU(2) spin symmetry, at total spin 0,
with the sites in snake order. It comes from the same state with 1,100 multiplets as our earlier entry, [#289](https://github.com/quantum-many-body-leaderboard/open-problems/pull/289). That state is above the
verifier's limit of 2,000 Tflop, so it has to be cut. #289 ranked multiplets by their total weight, block2's default. Here we rank them by their weight per
S^z state, because the verifier's cost counts states: a spin-2 multiplet costs five times as much as a singlet. We chose the number of multiplets at each bond
from the spectrum of the large state, 844 to 1,031 in the bulk, and optimised again at those sizes. The state is then expanded to the S^z basis with
Clebsch-Gordan coefficients, which changes nothing in it.
The largest bond dimension is 3,968, and by the verifier's own formula the contraction needs 1,912 Tflop and 13 GB.

| | energy per site (S.S) |
|---|---|
| this state | -0.4751062153 |
| our earlier entry, [#289](https://github.com/quantum-many-body-leaderboard/open-problems/pull/289), up to 989 multiplets | -0.4750915666 |
| best listed (DMRG, Marvin He) | -0.4746284271 |
| difference from the best listed | -4.78e-4 |
| our state with 1,100 multiplets, not submitted | -0.4752003 |

This is a separate entry, 1.46e-5 per site below [#289](https://github.com/quantum-many-body-leaderboard/open-problems/pull/289).

## Measurement

`energy_per_site` is the energy of the stored tensors. Our own research build of the verifier (jjoshua2/verifier, commit `986670bb`) contracted the
file twice, with two seeds, and gave -0.475106215259 both times, equal to block2's own value for the same tensors. Each run also drew 512 independent samples from the state; their mean energies are 0.6 and 1.5 standard errors from the contraction.
This build splits the contraction into S^z blocks, so a run takes minutes instead of hours; both seeds check the same exact contraction.
We have not run the unmodified verifier on this file. On our 10x10 state at J2 = 0.2, scored by both, the two agree (see below). `log.txt` has the
DMRG sweeps and the verifier's output.

Control: J1J2/square_100_O_0.2, [#587](https://github.com/quantum-many-body-leaderboard/open-problems/pull/587). Unmodified verifier v1.14.3 -0.565378488080, research build (commit `248067cf`) -0.565378488080.

## AI involvement

Claude Code chose the instance, wrote the DMRG and export scripts, ran them on CPU and scored the state. jjoshua2 set the goal
and approved the submission.
