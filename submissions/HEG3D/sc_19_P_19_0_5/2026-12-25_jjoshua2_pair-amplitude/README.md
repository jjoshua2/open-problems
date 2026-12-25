# Pair amplitude to second order and a motion of three electrons on HEG3D/sc_19_P_19_0_5

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person. Energies are hartree per electron, errors one standard error.

Energy -0.0672770 ± 0.0000029, from our run of the verifier. The best listed value is -0.0672511 ± 0.0000002. The lowest listed projected value is a fixed-node diffusion energy, -0.0672540 ± 0.0000005 ([arXiv:2202.04622](https://arxiv.org/abs/2202.04622)); this energy is below it as well.

**Idea.** In ring (random-phase) theory the ground state is a sum over two particle-hole pairs with energies d and d'. A trial state keeps a polynomial in d and d'. Order 0 is the pair function, order 1 (d + d') is backflow, order 2 has two terms: d d' is the correlated motion of two electrons, d² + d'² is a second-order backflow. Ring theory also gives the share of the correlation energy that each term takes, with no fitted number, and says that the two second-order terms are what the usual states lack most in the dense gas. From rs 5 up the next ingredient is a motion of three electrons.

**State.** 351 numbers in all:

    psi = exp(U) det (1 + P + lifts)

- U: contact terms with the slopes 1/2 and 1/4 per bohr, pair functions as sums of plane waves, and three-electron terms (squares of neighbour sums). Their sum U3 enters as c N tanh(U3 / (c N)) with c = 0.2. In ordinary positions this changes little, but in a crowd of M electrons U3 would grow like M³ and the Coulomb repulsion only like M², and from about 100 electrons on that gives crowds false weight.
- Orbital k of electron i: exp(i k.X_i - k.Z_i.k). X_i is the backflow coordinate, the tensor Z_i its second order.
- Motion of three electrons: X_i also gets the sum over j of r_ff' H_ij^f (V_i^f' - V_j^f'), with H_ij^f = sum over G in star f of g g cos(G.r_ij) / N, V_i^f = sum over j and G in f of g sin(G.r_ij) / N, g = G/|G|. Electron i follows a neighbour j that is itself pushed aside by a third electron. The wave equation gives the size of this term without a fitted number, `theory/motion.py`. Here its 49 numbers were trained from zero, and they take the shape that the formula asks for (correlation 0.98).
- P: correlated motion of all pairs, sum over i < j of tau_ab(r_ij) d_a d_b acting on the determinants.
- Lifts of two electrons of equal spin over the Fermi surface, k, l to K, L with K + L = k + l, one number for each class: sum over the pairs {k, l} of m_c [R(K <- k) R(L <- l) - R(L <- k) R(K <- l)] / N, R: ratio of the determinants with one orbital replaced.

The state stays finite where a determinant vanishes, so its zeros are not those of the determinants.

**Training.** Started from random-phase theory for this cell and density (`theory/derive.py`). Two steps with 16,000 samples each in the numbers of the pair terms and the three-electron terms of the pair function, then two damped steps in all numbers together with the two new terms, the motion of three electrons and the lifts of equal spins, which started from zero. Newton steps on the energy, with a curvature that stays finite at the zeros of the state, on 4 CPU cores. The share of a model curvature and the length of each step are chosen on independent walkers.

**Code.** At the commit in `metadata.yaml`: `qmbl-heg3d-pair-amplitude/state.py` is the log psi for the verifier (JAX, double precision), `research/gas-pair-amplitude/` holds the theory, the C++ engine used for training and sampling and a README with all results. The JAX state hands the verifier its gradient and Laplacian in closed form through a derivative rule. That is several times faster than plain automatic differentiation and agrees with it to rounding (`check.py`). Code and checkpoint are Apache-2.0.

## Measurement

`energy_per_site` comes from our runs of the verifier in this table, with the parameters fixed before.

Our runs of the verifier's `score` (v1.14.3, CPU, state loaded in the scorer's own process with `QMBL_ISOLATE=0`):

| seed | samples | energy | status | gates that did not pass outright |
|---|---|---|---|---|
| 7805 | 65,536 | -0.067277 ± 0.000003 | pass, qualified | none |

## Checks

- `op_verify.py logpsi-check` passes on 16 configurations, against the C++ engine.
- The derivatives of the engine agree with finite differences (`engine/test.cpp`).
- The local energies of the engine and of the verifier's own Hamiltonian agree on these configurations: the largest difference is 7.0e-10 per electron.
- Chains that start with all electrons in a box of a tenth to a half of the cell edge leave it at once and do not come back (`engine/crowd.cpp`), so no weight hides in crowded positions.

## AI involvement

Claude Opus 5.6 in Claude Code found the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
