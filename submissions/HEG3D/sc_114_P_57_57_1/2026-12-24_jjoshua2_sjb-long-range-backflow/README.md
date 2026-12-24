# HEG3D/sc_114_P_57_57_1: Slater-Jastrow-backflow with long-range backflow and a three-body factor

**Update.** This entry first held a state without long-range backflow, with 599798.2 +- 21.6 microhartree per electron. It now holds a new state, refitted with long-range backflow, with 407 microhartree per electron less.

**State.** Plane-wave determinants of backflow coordinates times a Jastrow factor, for 57+57 electrons in the simple cubic cell at the Gamma point:

- pair terms and backflow for same and opposite spin, polynomials cut off smoothly at half the cell, with the exact contact slopes. The like-spin backflow has zero slope at contact, so it doesn't spoil the cusp;
- plane-wave backflow: each electron also moves by a sum over the first 8 shells of G times sin(G.r), over all other electrons, with one coefficient per shell for the charge and one for the spin. It carries the part of the backflow beyond half the cell;
- plane-wave terms on the first 8 shells for the charge density and for the spin density;
- a three-body term: products of eight vectors per electron, each a sum over neighbors (four radial shapes, same and opposite spin), 36 coefficients. Each electron's term is capped at 2 by a tanh.

99 free numbers. The fit used stochastic reconfiguration on 400 to 600 walkers and started from the state of this cell without long-range backflow. The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (Apache-2.0). The code is an independent implementation.

## Measurement

**599390.7 +- 16.3 microhartree per electron**, from two runs made after the fit:

| run | moves | samples | energy | split R-hat |
|---|---|---:|---:|---:|
| 1 | all electrons | 65536 | 599384.2 +- 22.8 | 1.0055 |
| 2 | one electron | 65536 | 599397.4 +- 23.2 | 1.0047 |

The runs differ by 0.4 combined standard errors. The listed variational value is 603950.0 +- 250.0 (Kwon, Ceperley and Martin, 1998, Slater-Jastrow). This state is 4559 microhartree per electron lower.

**How it was measured.** This is not an official verifier run. We called the verifier's own evaluate() for the electron gas (v1.14.3), with its statistics and its checks of the state, and ran the inner loops in our own CPU code: the same Metropolis moves and the local energy. Our local energy matches the verifier's to 1e-9 relative on test configurations, and the packaged state.py returns the sampler's log|psi| to 1e-12. One difference: run 2 was warmed up for 300 sweeps, where the verifier uses 2280. The check of two kinetic-energy codes used 64 samples (the verifier uses 256).

**Checks.** No gate failed. Warnings: run 1: tails; run 2: tails (a tail-index warning means that the local energy has rare large values next to nodes). Kinetic energy from the Laplacian against the gradient: 1.0 and 1.2 standard errors apart. Largest B in the compression check: 4.5 and 7.5.

**Crowded starts.** Without a cap, a three-body term like this one can put its weight where electrons crowd together, and ordinary chains never see it. So we started 126 chains from crowded or spin-separated configurations (all electrons squeezed, a dense clump, spins in separate layers, one spin squeezed). All of them relaxed to the ordinary state: 599421.3 +- 89.2 microhartree per electron from crowded starts and 599457.2 +- 82.1 from ordinary ones, in short runs. 60 more chains started with a single dense cluster of 6 to 30 electrons, and all of those clusters dissolved.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the submission.

Code and weights: https://github.com/jjoshua2/open-problems/tree/569560e66e4291f938e93f0212bc83f2dbd10a4e/research/heg3d-cubes/claude-q14/longrange/entries/sc_114_P_57_57_1
