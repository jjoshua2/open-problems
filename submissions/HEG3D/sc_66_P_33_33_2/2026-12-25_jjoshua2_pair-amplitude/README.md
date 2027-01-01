# HEG3D/sc_66_P_33_33_2: pair amplitude to second order, with correlated pair motion

**Update.** This entry first held a Slater-Jastrow-backflow state with -3178.4 +- 9.0 microhartree per electron. It now holds a new kind of state, with 295 microhartree per electron less.

**Idea.** In ring (random-phase) theory the ground state is a sum over two particle-hole pairs with energies d and d'. A trial state keeps a polynomial in d and d'. Order 0 is the pair function, order 1 (d + d') is backflow, and order 2 has two terms: d d' is the correlated motion of two electrons, d^2 + d'^2 is a second-order backflow. The usual states lack these two second-order terms, and in the dense gas they are what is missing most.

**State.** psi = exp(U) det_up det_down (1 + P), for 33+33 electrons in the simple cubic cell at the Gamma point:

- U: contact terms with the exact slopes, pair functions as sums of plane waves, and three-electron terms (products of neighbor sums). Their total W enters as c N tanh(W / (c N)) with c = 0.2, so it can't grow without limit in a crowd;
- orbital k of electron i: exp(i k.X_i - k.Z_i.k), with the backflow coordinate X_i and its second-order tensor Z_i, both sums of plane waves;
- P: correlated motion of all pairs, a sum over i < j of tau(r_ij) d_a d_b acting on the determinants, plus lifts: two electrons of opposite spin go from inside the Fermi sea to orbitals outside, with one number per class of lifts.

Like and unlike spins have their own numbers, 1058 in all. The state stays finite where a determinant vanishes, so its zeros are not those of the determinants.

**Where the numbers come from.** Not from training them one by one. Ring theory gives all of them. A law that we fitted to cells of 14 to 54 electrons corrects them with about 40 smooth factors that grow like the square root of rs. Then one step in those 40 factors, from forces sampled in this cell, gives the final values.

## Measurement

**-3473.5 +- 8.0 microhartree per electron**, from two runs made after the fit:

| run | moves | samples | energy | split R-hat |
|---|---|---:|---:|---:|
| 1 | all electrons | 65536 | -3474.1 +- 11.5 | 1.0066 |
| 2 | one electron | 65536 | -3472.9 +- 11.1 | 1.0052 |

The runs differ by 0.1 combined standard errors. No variational value is listed. The listed projected value is -2080.0 +- 40.0 (fixed-node diffusion with Slater-Jastrow nodes, Fantoni, 2013). This state is 1393 microhartree per electron lower. A projected value is no strict bound for this comparison: its nodes are those of a state without backflow, and backflow moves them.

**How it was measured.** This is not an official verifier run. We called the verifier's own evaluate() for the electron gas (v1.14.3), with its statistics and its checks of the state, and ran the inner loops in our own CPU code: the same Metropolis moves and the local energy. Our local energy matches the verifier's to 3e-9 hartree per electron on test configurations, and the packaged state.py returns the sampler's log|psi| to 1e-12. One difference: run 2 was warmed up for 300 sweeps, where the verifier uses 2000. The check of two kinetic-energy codes used 64 samples (the verifier uses 256).

**Checks.** No gate failed. No warnings. Kinetic energy from the Laplacian against the gradient: 0.5 and 1.5 standard errors apart. Largest B in the compression check: 5.2 and 4.5.

**Crowded starts.** Without a cap, three-electron terms can put weight where electrons crowd together, and ordinary chains never see it. So we started 96 chains from crowded or spin-separated configurations (all electrons squeezed, half of them in a clump, spins in separate layers, one spin squeezed, a dense cluster of 6 to 30 electrons). All of them relaxed to the ordinary state: -3445 +- 115 microhartree per electron from crowded starts and -3535 +- 211 from ordinary ones, in short runs.

## AI involvement

AI systems found the terms, wrote the code, made and measured the state, and wrote this text. A person approved the submission.

Code and weights: https://github.com/jjoshua2/open-problems/tree/4e2ae9a3917157c4b53b8cf161c33a28665d1100/research/heg3d-cubes/claude-q14/pair-motion/entries/sc_66_P_33_33_2. The theory, the law and the C++ engine are in `research/gas-pair-amplitude` on the branch `claude/project-thread-lvyxf2` of the same repository (commit bb15805b).
