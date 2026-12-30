# HEG3D/sc_114_P_57_57_2: pair amplitude to second order, with correlated pair motion

**New entry, not an update.** Our open entry [#124](https://github.com/quantum-many-body-leaderboard/open-problems/pull/124) for this cell holds a Slater-Jastrow-backflow state with plane-wave backflow, at 4432.0 +- 7.2 microhartree per electron. The state here is another kind and 407 lower. That entry is not changed.

**Idea.** In ring (random-phase) theory the ground state is a sum over two particle-hole pairs with energies d and d'. A trial state keeps a polynomial in d and d'. Order 0 is the pair function, order 1 (d + d') is backflow, and order 2 has two terms: d d' is the correlated motion of two electrons, d^2 + d'^2 is a second-order backflow. The usual states lack these two second-order terms, and in the dense gas they are what is missing most.

**State.** psi = exp(U) det_up det_down (1 + P), for 57+57 electrons in the simple cubic cell at the Gamma point:

- U: contact terms with the exact slopes, pair functions as sums of plane waves, and three-electron terms (products of neighbor sums). Their total W enters as c N tanh(W / (c N)) with c = 0.2, so it can't grow without limit in a crowd;
- orbital k of electron i: exp(i k.X_i - k.Z_i.k), with the backflow coordinate X_i and its second-order tensor Z_i, both sums of plane waves;
- P: correlated motion of all pairs, a sum over i < j of tau(r_ij) d_a d_b acting on the determinants, plus lifts: two electrons of opposite spin go from inside the Fermi sea to orbitals outside, with one number per class of lifts.

Like and unlike spins have their own numbers, 2708 in all. The state stays finite where a determinant vanishes, so its zeros are not those of the determinants.

**Where the numbers come from.** Nothing was trained in this cell. Ring theory gives all the numbers. A law that we fitted to cells of 14 to 54 electrons corrects them with about 40 smooth factors that grow like the square root of rs. No sample of this cell was used before the two runs below.

## Measurement

**4025.3 +- 13.1 microhartree per electron**, from two accelerated runs with new seeds, one with each of the verifier's two samplers:

| run | moves | seed | samples | energy | split R-hat |
|---|---|---:|---:|---:|---:|
| 1 | all electrons | 511 | 16384 | 4025.8 +- 17.8 | 1.0263 |
| 2 | one electron | 612 | 16384 | 4024.8 +- 19.4 | 1.0249 |

The runs differ by 0.0 combined standard errors. The only listed value is a projected one, 4870 +- 60 (phaseless auxiliary-field Monte Carlo, Lee et al., 2019). This state is 845 microhartree per electron lower. A projected value is no strict bound for this comparison.

**How it was measured.** These are not runs of the unmodified verifier, and QMBL has not measured this state. We called the verifier's own evaluate() for the electron gas (v1.14.3), with its statistics and its checks of the state, and ran the inner loops in our own CPU code: the same Metropolis moves and the local energy. Three settings are smaller than the verifier's: each run took 16,384 samples instead of 65,536, run 2 was warmed up for 60 sweeps instead of 2280, and the check of two kinetic-energy codes used 16 samples instead of 256. The packaged state has not been timed on a GPU.

**Our code against the packaged state.** The research verifier of our fork (2.10.0, `compare-evaluators`) compared both on 16 samples of the two runs and 4 crowded configurations. On all 20 rows log|psi|, the sign, both kinetic energies and the local energy agree. Tolerances: 1e-6 for log|psi|, 1e-8 relative for the energies.

**Checks.** Both runs qualified. Warnings: run 1: rhat, modes; run 2: rhat, modes, kinetic_estimators. rhat: the chains mix more slowly than the strictest limit. modes: some chains stood for a while at a higher log|psi| than the others. Kinetic energy from the Laplacian against the gradient: 0.1 and 3.7 standard errors apart. The gradient estimate is the noisy one, because it has rare large values next to nodes: 34.77 and 33.53 hartree for the whole cell in the two runs, against 34.70 and 34.72 from the Laplacian, which enters the energy. Largest B in the compression check: 4.0 and 5.8.

**Crowded starts.** Without a cap, three-electron terms can put weight where electrons crowd together, and ordinary chains never see it. So we started 96 chains from crowded or spin-separated configurations (all electrons squeezed, half of them in a clump, spins in separate layers, one spin squeezed, a dense cluster of 6 to 30 electrons). All of them relaxed to the ordinary state: 4091 +- 100 microhartree per electron from crowded starts and 4089 +- 146 from ordinary ones, in short runs.

## AI involvement

AI systems found the terms, wrote the code, made and measured the state, and wrote this text. A person set the goal and approved the entry.

Code, weights, both score files and the comparison: https://github.com/jjoshua2/open-problems/tree/69814490a89da0cceeff6ef48c6db758f4483736/research/heg3d-cubes/claude-q14/pair-motion/entries/sc_114_P_57_57_2. The theory, the law and the C++ engine are in `research/gas-pair-amplitude` on the branch `claude/project-thread-lvyxf2` of the same repository (commit bb15805b).
