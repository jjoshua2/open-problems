# HEG3D/sc_114_P_57_57_1: pair amplitude to second order, with correlated pair motion

**New entry, not an update.** Our open entry [#271](https://github.com/quantum-many-body-leaderboard/open-problems/pull/271) for this cell holds a Slater-Jastrow-backflow state with plane-wave backflow, at 599390.7 +- 16.3 microhartree per electron. The state here is another kind and 770 lower. That entry is not changed.

**Idea.** In ring (random-phase) theory the ground state is a sum over two particle-hole pairs with energies d and d'. A trial state keeps a polynomial in d and d'. Order 0 is the pair function, order 1 (d + d') is backflow, and order 2 has two terms: d d' is the correlated motion of two electrons, d^2 + d'^2 is a second-order backflow. The usual states lack these two second-order terms, and in the dense gas they are what is missing most.

**State.** psi = exp(U) det_up det_down (1 + P), for 57+57 electrons in the simple cubic cell at the Gamma point:

- U: contact terms with the exact slopes, pair functions as sums of plane waves, and three-electron terms (products of neighbor sums). Their total W enters as c N tanh(W / (c N)) with c = 0.2, so it can't grow without limit in a crowd;
- orbital k of electron i: exp(i k.X_i - k.Z_i.k), with the backflow coordinate X_i and its second-order tensor Z_i, both sums of plane waves;
- P: correlated motion of all pairs, a sum over i < j of tau(r_ij) d_a d_b acting on the determinants, plus lifts: two electrons of opposite spin go from inside the Fermi sea to orbitals outside, with one number per class of lifts.

Like and unlike spins have their own numbers, 2708 in all. The state stays finite where a determinant vanishes, so its zeros are not those of the determinants.

**Where the numbers come from.** Nothing was trained in this cell. Ring theory gives all the numbers. A law that we fitted to cells of 14 to 54 electrons corrects them with about 40 smooth factors that grow like the square root of rs. No sample of this cell was used before the two runs below.

## Measurement

**598620.8 +- 23.7 microhartree per electron**, from two accelerated runs with new seeds, one with each of the verifier's two samplers:

| run | moves | seed | samples | energy | split R-hat |
|---|---|---:|---:|---:|---:|
| 1 | all electrons | 713 | 16384 | 598633.5 +- 32.2 | 1.0257 |
| 2 | one electron | 814 | 16384 | 598605.8 +- 35.0 | 1.0200 |

The runs differ by 0.6 combined standard errors. The best listed variational value is 603950 +- 250 (Kwon, Ceperley and Martin, 1998, Slater-Jastrow). This state is 5329 microhartree per electron lower. The listed projected value, 598770 +- 60 (phaseless auxiliary-field Monte Carlo, Lee et al., 2019), is 149 higher than this state, 2.3 combined standard errors. A projected value is no strict bound for this comparison.

**How it was measured.** These are not runs of the unmodified verifier, and QMBL has not measured this state. We called the verifier's own evaluate() for the electron gas (v1.14.3), with its statistics and its checks of the state, and ran the inner loops in our own CPU code: the same Metropolis moves and the local energy. Three settings are smaller than the verifier's: each run took 16,384 samples instead of 65,536, run 2 was warmed up for 60 sweeps instead of 2280, and the check of two kinetic-energy codes used 16 samples instead of 256. The packaged state has not been timed on a GPU.

**Our code against the packaged state.** The research verifier of our fork (2.10.0, `compare-evaluators`) compared both on 16 samples of the two runs and 4 crowded configurations. log|psi|, the sign, both kinetic energies and the local energy agree on 19 of the 20 rows. Tolerances: 1e-6 for log|psi|, 1e-8 relative for the energies. The exception is a crowded row: the local energy is off by up to 6e-06 hartree; the kinetic energy from the gradient, which does not enter the energy, is off by up to 0.03 hartree. Its log|psi| is 11, against at least 162 in the samples, so it carries no weight.

**Checks.** Both runs qualified. Warnings: run 1: rhat, modes; run 2: rhat, modes. rhat: the chains mix more slowly than the strictest limit. modes: some chains stood for a while at a higher log|psi| than the others. Kinetic energy from the Laplacian against the gradient: 1.2 and 1.0 standard errors apart. Largest B in the compression check: 3.6 and 4.9.

**Crowded starts.** Without a cap, three-electron terms can put weight where electrons crowd together, and ordinary chains never see it. So we started 96 chains from crowded or spin-separated configurations (all electrons squeezed, half of them in a clump, spins in separate layers, one spin squeezed, a dense cluster of 6 to 30 electrons). All of them relaxed to the ordinary state: 598871 +- 187 microhartree per electron from crowded starts and 598732 +- 342 from ordinary ones, in short runs.

## AI involvement

AI systems found the terms, wrote the code, made and measured the state, and wrote this text. A person set the goal and approved the entry.

Code, weights, both score files and the comparison: https://github.com/jjoshua2/open-problems/tree/899bf43e17c8a35d794eb7a4742f274af0671fba/research/heg3d-cubes/claude-q14/pair-motion/entries/sc_114_P_57_57_1. The theory, the law and the C++ engine are in `research/gas-pair-amplitude` on the branch `claude/project-thread-lvyxf2` of the same repository (commit bb15805b).
