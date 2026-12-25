# Pair amplitude to second order on HEG3D/fcc_102_P_51_51_2

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person. Energies are hartree per electron, errors one standard error.

Energy -0.0008271 ± 0.0000439, from our run of the verifier. The best listed value is 0.0008100 ± 0.0000200. That value is a published fixed-node diffusion Monte Carlo energy ([arXiv:1001.5002](https://arxiv.org/abs/1001.5002)). No exact energy is known for this cell. A size formula fitted to other cells had put it near -0.0008 before this run.

**This run is too short to qualify.** It has 128 chains with 32 samples each (4,096 in all), and it fails the verifier's convergence test: the largest split R-hat is 1.10, for log|psi|, and at most 1.05 is allowed (for the energy alone it is 1.02). All other gates pass or warn, and all physics gates pass. Going by our runs of smaller cells the test needs at least 16,384 samples. The energy and its error bar are therefore provisional, and the official measurement should decide.

**Idea.** In ring (random-phase) theory the ground state is a sum over two particle-hole pairs with energies d and d'. A trial state keeps a polynomial in d and d'. Order 0 is the pair function, order 1 (d + d') is backflow, order 2 has two terms: d d' is the correlated motion of two electrons, d² + d'² is a second-order backflow. Ring theory also gives the share of the correlation energy that each term takes, with no fitted number, and says that the two second-order terms are what the usual states lack most in the dense gas.

**State.** 1647 numbers in all:

    psi = exp(U) det_up det_down (1 + P)

- U: contact terms with the slopes 1/2 and 1/4 per bohr, pair functions as sums of plane waves, and three-electron terms (squares of neighbour sums). Their sum U3 enters as c N tanh(U3 / (c N)) with c = 0.2. In ordinary positions this changes little, but in a crowd of M electrons U3 would grow like M³ and the Coulomb repulsion only like M², and from about 100 electrons on that gives crowds false weight.
- Orbital k of electron i: exp(i k.X_i - k.Z_i.k). X_i is the backflow coordinate, the tensor Z_i its second order.
- P: correlated motion of all pairs, sum over i < j of tau_ab(r_ij) d_a d_b acting on the determinants.
- Lifts: two electrons of opposite spin go from k, l inside the Fermi sea to K, L outside, K + L = k + l. One number for each class of lifts, for the lowest excitation energies only. The polynomial of the other terms is worst there.

Like and unlike spins have their own numbers. The state stays finite where a determinant vanishes, so its zeros are not those of the determinants.

**Theory and a law from smaller cells, nothing trained here.** Random-phase theory for this cell and density gives every number of the state, with nothing fitted: `python3 theory/derive.py fcc 51 51 2 state.txt 90 40 10 11 like=40`, a few minutes on one CPU core. What this theory misses is the same in cells of every size: all terms of one kind are multiplied by a smooth function of the wave number that is close to 1 and moves away from it like the square root of rs. These functions have about 80 numbers in all, learned from other cells with 14 to 54 electrons at rs 0.5 to 20 (`research/gas-pair-amplitude/collective`, `law.txt`). No sample of this cell was used to make the state.

**Code.** At the commit in `metadata.yaml`: `qmbl-heg3d-pair-amplitude/state.py` is the log psi for the verifier (JAX, double precision), `research/gas-pair-amplitude/` holds the theory, the C++ engine used for training and sampling and a README with all results. The JAX state hands the verifier its gradient and Laplacian in closed form through a derivative rule. That is several times faster than plain automatic differentiation and agrees with it to rounding (`check.py`). Code and checkpoint are Apache-2.0.

## Measurement

`energy_per_site` comes from our runs of the verifier in this table, with the parameters fixed before.

Our runs of the verifier's `score` (v1.14.3, CPU, state loaded in the scorer's own process with `QMBL_ISOLATE=0`):

| seed | samples | energy | status | gates that did not pass outright |
|---|---|---|---|---|
| 7712 | 4,096 | -0.000827 ± 0.000044 | fail, not qualified | rhat fail (max split R-hat (bulk/folded, e_loc and log&#124;psi&#124;) = 1.1015); ess warn (ESS bulk 3517, tail 4081, IAT 1.14); modes warn (high-log&#124;psi&#124; chains 0.117 at +1.25, weight 1.43) |

Runs with fewer than 65,536 samples are shorter than the official ones.

## Checks

- `op_verify.py logpsi-check` passes on 16 configurations, against the C++ engine.
- The derivatives of the engine agree with finite differences (`engine/test.cpp`).
- The local energies of the engine and of the verifier's own Hamiltonian agree on these configurations: the largest difference is 7.4e-10 per electron.
- Chains that start with all electrons in a box of a tenth or a fifth of the cell edge spread over the cell and reach the weight of ordinary positions (`engine/crowd.cpp`), so no weight hides in crowded positions.

## AI involvement

Claude Opus 5.6 in Claude Code found the terms, wrote the code, derived the state and measured it. The account owner set the goal and the general direction.
