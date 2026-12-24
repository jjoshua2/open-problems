# Pair amplitude to second order on HEG3D/fcc_54_P_27_27_2

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person. Energies are hartree per electron, errors one standard error.

Energy 0.0026369 ± 0.0000278, from our own sampling. The best listed value is 0.0042600 ± 0.0000200. That value is a published fixed-node diffusion Monte Carlo energy ([arXiv:1001.5002](https://arxiv.org/abs/1001.5002)). No exact energy is known for this cell. A size formula fitted to other cells had put it at about 0.00254 before this run.

**Idea.** In ring (random-phase) theory the ground state is a sum over two particle-hole pairs with energies d and d'. A trial state keeps a polynomial in d and d'. Order 0 is the pair function, order 1 (d + d') is backflow, order 2 has two terms: d d' is the correlated motion of two electrons, d² + d'² is a second-order backflow. Ring theory also gives the share of the correlation energy that each term takes, with no fitted number, and says that the two second-order terms are what the usual states lack most in the dense gas.

**State.** 728 numbers in all:

    psi = exp(U) det_up det_down (1 + P)

- U: contact terms with the slopes 1/2 and 1/4 per bohr, pair functions as sums of plane waves, and three-electron terms (squares of neighbour sums).
- Orbital k of electron i: exp(i k.X_i - k.Z_i.k). X_i is the backflow coordinate, the tensor Z_i its second order.
- P: correlated motion of all pairs, sum over i < j of tau_ab(r_ij) d_a d_b acting on the determinants.
- Lifts: two electrons of opposite spin go from k, l inside the Fermi sea to K, L outside, K + L = k + l. One number for each class of lifts, for the lowest excitation energies only. The polynomial of the other terms is worst there.

Like and unlike spins have their own numbers. The state stays finite where a determinant vanishes, so its zeros are not those of the determinants.

**Theory, then one step in 40 numbers.** Random-phase theory for this cell and density gives every number of the state, with nothing fitted: `python3 theory/derive.py fcc 27 27 2 state.txt 59 30 8 7 like=30`, a few minutes on one CPU core. Then all terms of one kind are multiplied by a common smooth function of the wave number close to 1. These functions have 40 numbers in all, and one Newton step on the energy from 2,000 samples sets them (`research/gas-pair-amplitude/collective` at commit 5e4478cc).

**Code.** At the commit in `metadata.yaml`: `qmbl-heg3d-pair-amplitude/state.py` is the log psi for the verifier (JAX, double precision), `research/gas-pair-amplitude/` holds the theory, the C++ engine used for training and sampling and a README with all results. The JAX state hands the verifier its gradient and Laplacian in closed form through a derivative rule. That is several times faster than plain automatic differentiation and agrees with it to rounding (`check.py`). Code and checkpoint are Apache-2.0.

## Measurement

`energy_per_site` comes from 12,000 samples of our own C++ sampler in 1 run, with the parameters fixed and fresh seeds. The error bar comes from the spread of the chain means. The chains sample psi² times a smooth factor that favours the zeros of the state, and the energy is reweighted.

Our runs of the verifier's `score` (v1.14.3, CPU, state loaded in the scorer's own process with `QMBL_ISOLATE=0`):

| seed | samples | energy | status | gates that did not pass outright |
|---|---|---|---|---|
| 7701 | 16,384 | 0.002657 ± 0.000025 | warn, qualified | rhat warn (max split R-hat (bulk/folded, e_loc and log&#124;psi&#124;) = 1.0217); modes warn (high-log&#124;psi&#124; chains 0.016 at +1.23, weight 0.183) |

Runs with fewer than 65,536 samples are shorter than the official ones.

## Checks

- `op_verify.py logpsi-check` passes on 64 configurations, against the C++ engine.
- The derivatives of the engine agree with finite differences (`engine/test.cpp`).
- The local energies of the engine and of the verifier's own Hamiltonian agree on these configurations: the largest difference is 9.6e-10 per electron.
- Chains that start with all electrons in a box of a tenth to a half of the cell edge leave it at once and do not come back (`engine/crowd.cpp`), so no weight hides in crowded positions.

## AI involvement

Claude Opus 5.6 in Claude Code found the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
