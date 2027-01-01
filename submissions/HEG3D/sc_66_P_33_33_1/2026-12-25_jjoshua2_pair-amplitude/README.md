# HEG3D/sc_66_P_33_33_1: pair amplitude to second order, with correlated pair motion

**Update.** This entry first held a Slater-Jastrow-backflow state with 571207.0 +- 19.4 microhartree per electron. It now holds a new kind of state, with 491 microhartree per electron less.

**Idea.** In ring (random-phase) theory the ground state is a sum over two particle-hole pairs with energies d and d'. A trial state keeps a polynomial in d and d'. Order 0 is the pair function, order 1 (d + d') is backflow, and order 2 has two terms: d d' is the correlated motion of two electrons, d^2 + d'^2 is a second-order backflow. The usual states lack these two second-order terms, and in the dense gas they are what is missing most.

**State.** psi = exp(U) det_up det_down (1 + P), for 33+33 electrons in the simple cubic cell at the Gamma point:

- U: contact terms with the exact slopes, pair functions as sums of plane waves, and three-electron terms (products of neighbor sums). Their total W enters as c N tanh(W / (c N)) with c = 0.2, so it can't grow without limit in a crowd;
- orbital k of electron i: exp(i k.X_i - k.Z_i.k), with the backflow coordinate X_i and its second-order tensor Z_i, both sums of plane waves;
- P: correlated motion of all pairs, a sum over i < j of tau(r_ij) d_a d_b acting on the determinants, plus lifts: two electrons of opposite spin go from inside the Fermi sea to orbitals outside, with one number per class of lifts.

Like and unlike spins have their own numbers, 1058 in all. The state stays finite where a determinant vanishes, so its zeros are not those of the determinants.

**Where the numbers come from.** Not from training them one by one. Ring theory gives all of them. A law that we fitted to cells of 14 to 54 electrons corrects them with about 40 smooth factors that grow like the square root of rs. Then one step in those 40 factors, from forces sampled in this cell, gives the final values.

## Measurement

**570716.4 +- 13.2 microhartree per electron**, from two runs made after the fit:

| run | moves | samples | energy | split R-hat |
|---|---|---:|---:|---:|
| 1 | all electrons | 65536 | 570719.4 +- 17.8 | 1.0054 |
| 2 | one electron | 65536 | 570712.7 +- 19.7 | 1.0054 |

The runs differ by 0.3 combined standard errors. The listed variational value is 574800.0 +- 250.0 (Kwon, Ceperley and Martin, 1998, Slater-Jastrow). This state is 4084 microhartree per electron lower. The listed projected value is 572895.0 +- 35.0 (fixed-node diffusion with Slater-Jastrow nodes, Fantoni, 2013). This state is 2179 microhartree per electron lower. A projected value is no strict bound for this comparison: its nodes are those of a state without backflow, and backflow moves them. Another open entry for this cell (pull request 206, scidis) states 570957.1 +- 17.7. This state is 241 microhartree per electron lower.

**How it was measured.** This is not an official verifier run. We called the verifier's own evaluate() for the electron gas (v1.14.3), with its statistics and its checks of the state, and ran the inner loops in our own CPU code: the same Metropolis moves and the local energy. Our local energy matches the verifier's to 3e-9 hartree per electron on test configurations, and the packaged state.py returns the sampler's log|psi| to 1e-12. One difference: run 2 was warmed up for 300 sweeps, where the verifier uses 2000. The check of two kinetic-energy codes used 64 samples (the verifier uses 256).

**Checks.** No gate failed. Warnings: run 1: tails; run 2: kinetic_estimators (a tail-index warning means that the local energy has rare large values next to nodes). Kinetic energy from the Laplacian against the gradient: 0.3 and 3.5 standard errors apart. The gradient estimate is the noisy one, because it has rare large values next to nodes: it gave 74.45 and 73.07 hartree for the whole cell in the two runs, and the Laplacian, which enters the energy, gave 74.78 and 74.76. Largest B in the compression check: 7.2 and 5.0.

**Crowded starts.** Without a cap, three-electron terms can put weight where electrons crowd together, and ordinary chains never see it. So we started 96 chains from crowded or spin-separated configurations (all electrons squeezed, half of them in a clump, spins in separate layers, one spin squeezed, a dense cluster of 6 to 30 electrons). All of them relaxed to the ordinary state: 571142 +- 186 microhartree per electron from crowded starts and 570725 +- 238 from ordinary ones, in short runs.

## AI involvement

AI systems found the terms, wrote the code, made and measured the state, and wrote this text. A person approved the submission.

Code and weights: https://github.com/jjoshua2/open-problems/tree/cef3b7b33abe108ba81e76f52fed7caf8425826b/research/heg3d-cubes/claude-q14/pair-motion/entries/sc_66_P_33_33_1. The theory, the law and the C++ engine are in `research/gas-pair-amplitude` on the branch `claude/project-thread-lvyxf2` of the same repository (commit bb15805b).
