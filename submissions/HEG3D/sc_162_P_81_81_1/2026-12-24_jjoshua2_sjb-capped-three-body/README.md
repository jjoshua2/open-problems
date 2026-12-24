# HEG3D/sc_162_P_81_81_1: Slater-Jastrow-backflow with a three-body factor

**State.** Plane-wave determinants of backflow coordinates times a Jastrow factor, for 81+81 electrons in the simple cubic cell at the Gamma point:

- pair terms and backflow for same and opposite spin, polynomials cut off smoothly at half the cell, with the exact contact slopes. The like-spin backflow has zero slope at contact, so it doesn't spoil the cusp;
- plane-wave terms on the first 8 shells for the charge density and for the spin density;
- a three-body term: products of eight vectors per electron, each a sum over neighbors (four radial shapes, same and opposite spin), 36 coefficients. Each electron's term is capped at 2 by a tanh.

83 free numbers. The fit used stochastic reconfiguration on 400 to 600 walkers and started from smaller cells of ours. The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (Apache-2.0). The code is an independent implementation.

## Measurement

**555085.4 +- 14.0 microhartree per electron**, from two runs made after the fit:

| run | moves | samples | energy | split R-hat |
|---|---|---:|---:|---:|
| 1 | all electrons | 65536 | 555085.8 +- 19.7 | 1.0063 |
| 2 | one electron | 65536 | 555085.1 +- 19.9 | 1.0060 |

The runs differ by 0.0 combined standard errors. The listed variational value is 558100.0 +- 200.0 (Kwon, Ceperley and Martin, 1998, Slater-Jastrow). This state is 3015 microhartree per electron lower, 0.54%.

**How it was measured.** This is not an official verifier run. We called the verifier's own evaluate() for the electron gas (v1.14.3), with its statistics and its checks of the state, and ran the inner loops in our own CPU code: the same Metropolis moves and the local energy. Our local energy matches the verifier's to 1e-9 relative on test configurations, and the packaged state.py returns the sampler's log|psi| to 1e-12. One difference: run 2 was warmed up for 300 sweeps, where the verifier uses 3240. The check of two kinetic-energy codes used 16 samples, where the verifier uses 256.

**Checks.** No gate failed. Warnings: run 1: modes; run 2: tails (a tail-index warning means that the local energy has rare large values next to nodes). Kinetic energy from the Laplacian against the gradient: 1.3 and 1.3 standard errors apart. Largest B in the compression check: 4.7 and 7.3.

**Crowded starts.** Without a cap, a three-body term like this one can put its weight where electrons crowd together, and ordinary chains never see it. So we started 126 chains from crowded or spin-separated configurations (all electrons squeezed, a dense clump, spins in separate layers, one spin squeezed). All of them relaxed to the ordinary state: 555090.1 +- 77.2 microhartree per electron from crowded starts and 554991.6 +- 73.9 from ordinary ones, in short runs. 60 more chains started with a single dense cluster of 6 to 30 electrons, and all of those clusters dissolved.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the submission.

Code and weights: https://github.com/jjoshua2/open-problems/tree/bd4cb4c53c24dd6b495f65bd0153444dc2ecd3f3/research/heg3d-cubes/claude-q14/entries/sc_162_P_81_81_1
