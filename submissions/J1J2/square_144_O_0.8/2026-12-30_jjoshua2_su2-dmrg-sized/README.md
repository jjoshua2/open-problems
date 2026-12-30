# Spin-symmetric DMRG on J1J2/square_144_O_0.8

A matrix product state for the open 12x12 J1-J2 model at J2 = 0.8, optimised by DMRG in block2 with SU(2) spin symmetry, at total spin 0,
with the sites in snake order. We continued the state of our earlier entry, [#293](https://github.com/quantum-many-body-leaderboard/open-problems/pull/293) (650 multiplets), to 1,100, which is above
the verifier's limit of 2,000 Tflop. Then we chose the number of multiplets at each bond from the spectrum of that state, 702 to 794 in the bulk,
and optimised again at those sizes. Multiplets are kept by their weight per S^z state, because the verifier's cost counts states: a spin-2 multiplet
costs five times as much as a singlet. The state is then expanded to the S^z basis with Clebsch-Gordan coefficients, which changes nothing in it.
The largest bond dimension is 3,116, and by the verifier's own formula the contraction needs 1,976 Tflop and 10 GB.

| | energy per site (S.S) |
|---|---|
| this state | -0.5239893048 |
| our earlier entry, [#293](https://github.com/quantum-many-body-leaderboard/open-problems/pull/293), 650 multiplets at every bond | -0.5237327357 |
| best listed (VMC, Chen et al. 2023) | -0.5236425000 |
| difference from the best listed | -3.47e-4 |
| our state with 1,100 multiplets, not submitted | -0.5249874 |

This is a separate entry, 2.57e-4 per site below [#293](https://github.com/quantum-many-body-leaderboard/open-problems/pull/293).

## Measurement

`energy_per_site` is the energy of the stored tensors. Our own research build of the verifier (jjoshua2/verifier, commit `248067cf`) contracted the
file twice, with two seeds, and gave -0.523989304772 both times, equal to block2's own value for the same tensors. Each run also drew 512 independent samples from the state; their mean energies are 0.3 and 0.9 standard errors from the contraction.
This build splits the contraction into S^z blocks, so a run takes minutes instead of hours; both seeds check the same exact contraction.
We have not run the unmodified verifier on this file. On our 10x10 state at J2 = 0.2, scored by both, the two agree (see below). `log.txt` has the
DMRG sweeps and the verifier's output.

Control: J1J2/square_100_O_0.2, [#587](https://github.com/quantum-many-body-leaderboard/open-problems/pull/587). Unmodified verifier v1.14.3 -0.565378488080, research build -0.565378488080.

## AI involvement

Claude Code chose the instance, wrote the DMRG and export scripts, ran them on CPU and scored the state. jjoshua2 set the goal
and approved the submission.
