# HEG3D/sc_162_P_81_81_10: Slater-Jastrow-backflow with a three-body factor

**Update.** This entry first held a smaller state with -53505.7 +- 21.0 microhartree per electron. It now holds a new state, fitted from another cell of ours, with 418 microhartree per electron less.

**State.** Plane-wave determinants of backflow coordinates times a Jastrow factor, for 81+81 electrons in the simple cubic cell at the Gamma point:

- pair terms and backflow for same and opposite spin, polynomials cut off smoothly at half the cell, with the exact contact slopes. The like-spin backflow has zero slope at contact, so it doesn't spoil the cusp;
- plane-wave terms on the first 8 shells for the charge density and for the spin density;
- a three-body term: products of eight vectors per electron, each a sum over neighbors (four radial shapes, same and opposite spin), 36 coefficients. Each electron's term is capped at 2 by a tanh.

83 free numbers. The fit used stochastic reconfiguration on 400 to 600 walkers and started from the state of another cell of ours. The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (Apache-2.0). The code is an independent implementation.

## Measurement

**-53924.0 +- 1.0 microhartree per electron**, from two runs made after the fit:

| run | moves | samples | energy | split R-hat |
|---|---|---:|---:|---:|
| 1 | all electrons | 65536 | -53924.7 +- 1.4 | 1.0099 |
| 2 | one electron | 65536 | -53923.3 +- 1.4 | 1.0095 |

The runs differ by 0.7 combined standard errors. The listed variational value is -53210.0 +- 5.0 (Kwon, Ceperley and Martin, 1998, Slater-Jastrow). This state is 714 microhartree per electron lower.

**How it was measured.** This is not an official verifier run. We called the verifier's own evaluate() for the electron gas (v1.14.3), with its statistics and its checks of the state, and ran the inner loops in our own CPU code: the same Metropolis moves and the local energy. Our local energy matches the verifier's to 1e-9 relative on test configurations, and the packaged state.py returns the sampler's log|psi| to 1e-12. One difference: run 2 was warmed up for 300 sweeps, where the verifier uses 3240. The check of two kinetic-energy codes used 16 samples (the verifier uses 256).

**Checks.** No gate failed. Warnings: run 1: tails, modes; run 2: tails, modes (a tail-index warning means that the local energy has rare large values next to nodes). Kinetic energy from the Laplacian against the gradient: 0.3 and 2.3 standard errors apart. Largest B in the compression check: 4.4 and 5.8.

**Crowded starts.** Without a cap, a three-body term like this one can put its weight where electrons crowd together, and ordinary chains never see it. So we started 126 chains from crowded or spin-separated configurations (all electrons squeezed, a dense clump, spins in separate layers, one spin squeezed). All of them relaxed to the ordinary state: -53929.0 +- 4.5 microhartree per electron from crowded starts and -53924.5 +- 4.5 from ordinary ones, in short runs. 60 more chains started with a single dense cluster of 6 to 30 electrons, and all of those clusters dissolved.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the submission.

Code and weights: https://github.com/jjoshua2/open-problems/tree/569560e66e4291f938e93f0212bc83f2dbd10a4e/research/heg3d-cubes/claude-q14/entries/sc_162_P_81_81_10
