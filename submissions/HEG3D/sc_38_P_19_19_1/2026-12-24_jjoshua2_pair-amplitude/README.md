# Pair amplitude to second order on HEG3D/sc_38_P_19_19_1

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person. Energies are hartree per electron, errors one standard error.

Energy 0.5246528 ± 0.0000276, from our own sampling. The best listed value is 0.5259306 ± 0.0000398. Coupled cluster with triple excitations gives 0.524480 ± 0.000210, so this state misses 0.41 ± 0.50% of the correlation energy and the listed one 3.4%.

**Idea.** In ring (random-phase) theory the ground state is a sum over two particle-hole pairs with energies d and d'. A trial state keeps a polynomial in d and d'. Order 0 is the pair function, order 1 (d + d') is backflow, order 2 has two terms: d d' is the correlated motion of two electrons, d² + d'² is a second-order backflow. Ring theory also gives the share of the correlation energy that each term takes, with no fitted number, and says that the two second-order terms are what the usual states lack most in the dense gas.

**State.** 441 numbers in all:

    psi = exp(U) det_up det_down (1 + P)

- U: contact terms with the slopes 1/2 and 1/4 per bohr, pair functions as sums of plane waves, and three-electron terms (squares of neighbour sums).
- Orbital k of electron i: exp(i k.X_i - k.Z_i.k). X_i is the backflow coordinate, the tensor Z_i its second order.
- P: correlated motion of all pairs, sum over i < j of tau_ab(r_ij) d_a d_b acting on the determinants.
- Lifts: two electrons of opposite spin go from k, l inside the Fermi sea to K, L outside, K + L = k + l. One number for each class of lifts, for the lowest excitation energies only. The polynomial of the other terms is worst there.

Like and unlike spins have their own numbers. The state stays finite where a determinant vanishes, so its zeros are not those of the determinants.

**Training.** Started from random-phase theory times ratios that our trained 14-electron state gave, then trained at this cell with short ranges of the second-order terms. Then the waves and lifts beyond the trained ranges were added with the values of theory (`theory/derive.py`), without more training. Newton steps on the energy, with a curvature that stays finite at the zeros of the state, on 4 CPU cores. The share of a model curvature and the length of each step are chosen on independent walkers.

**Code.** At the commit in `metadata.yaml`: `qmbl-heg3d-pair-amplitude/state.py` is the log psi for the verifier (JAX, double precision), `research/gas-pair-amplitude/` holds the theory, the C++ engine used for training and sampling and a README with all results. The JAX state hands the verifier its gradient and Laplacian in closed form through a derivative rule. That is several times faster than plain automatic differentiation and agrees with it to rounding (`check.py`). Code and checkpoint are Apache-2.0.

## Measurement

`energy_per_site` comes from 60,000 samples of our own C++ sampler in 1 run, with the parameters fixed and fresh seeds. The error bar comes from the spread of the chain means. The chains sample psi² times a smooth factor that favours the zeros of the state, and the energy is reweighted.

Our runs of the verifier's `score` (v1.14.3, CPU, state loaded in the scorer's own process with `QMBL_ISOLATE=0`):

| seed | samples | energy | status | gates that did not pass outright |
|---|---|---|---|---|
| 7301 | 65,536 | 0.524649 ± 0.000025 | warn, qualified | tails warn (Hill tail index 2.85 (sqrt-n 3.28, 0.1% 2.85)) |

## Checks

- `op_verify.py logpsi-check` passes on 64 configurations, against the C++ engine.
- The derivatives of the engine agree with finite differences (`engine/test.cpp`).
- The local energies of the engine and of the verifier's own Hamiltonian agree on the 64 configurations: the largest difference is 2.9e-09 per electron.
- Chains that start with all electrons in a box of a tenth to a half of the cell edge leave it at once and do not come back (`engine/crowd.cpp`), so no weight hides in crowded positions.

## AI involvement

Claude Opus 5.6 in Claude Code found the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
