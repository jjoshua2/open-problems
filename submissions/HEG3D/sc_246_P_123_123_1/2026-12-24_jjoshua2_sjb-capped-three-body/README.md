# HEG3D/sc_246_P_123_123_1: Slater-Jastrow-backflow with a three-body factor

**State.** Plane-wave determinants of backflow coordinates times a Jastrow factor, for 123+123 electrons in the simple cubic cell at the Gamma point:

- pair terms and backflow for same and opposite spin, polynomials cut off smoothly at half the cell, with the exact contact slopes. The like-spin backflow has zero slope at contact, so it doesn't spoil the cusp;
- plane-wave terms on the first 8 shells for the charge density and for the spin density;
- a three-body term: products of eight vectors per electron, each a sum over neighbors (four radial shapes, same and opposite spin), 36 coefficients. Each electron's term is capped at 2 by a tanh.

83 free numbers. The fit used stochastic reconfiguration on 400 to 600 walkers and started from smaller cells of ours. The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (Apache-2.0). The code is an independent implementation.

## Measurement

**593257.4 +- 11.7 microhartree per electron**, from two runs made after the fit:

| run | moves | samples | energy | split R-hat |
|---|---|---:|---:|---:|
| 1 | all electrons | 65536 | 593261.8 +- 16.4 | 1.0079 |
| 2 | one electron | 65536 | 593252.9 +- 16.7 | 1.0056 |

The runs differ by 0.4 combined standard errors. The listed variational value is 596900.0 +- 150.0 (Kwon, Ceperley and Martin, 1998, Slater-Jastrow). This state is 3643 microhartree per electron lower, 0.61%.

**How it was measured.** This is not an official verifier run. We called the verifier's own evaluate() for the electron gas (v1.14.3), with its statistics and its checks of the state, and ran the inner loops in our own CPU code: the same Metropolis moves and the local energy. Our local energy matches the verifier's to 1e-9 relative on test configurations, and the packaged state.py returns the sampler's log|psi| to 1e-12. One difference: run 2 was warmed up for 300 sweeps, where the verifier uses 4920. The check of two kinetic-energy codes used 8 samples (the verifier uses 256). In run 1 this check failed at first, on 8 samples: the two means differed by 8.3e-04 hartree, against a limit of 6.9e-04. The finite-difference values scatter by about 1e-3 hartree per sample, which 8 samples don't average out. On 64 samples of the same run the means differ by 1.2e-04 and the check passes.

**Checks.** One gate failed at first and passed when run on more samples (above). No other gate failed. Warnings: run 1: tails, modes; run 2: tails, modes (a tail-index warning means that the local energy has rare large values next to nodes). Kinetic energy from the Laplacian against the gradient: 0.6 and 0.8 standard errors apart. Largest B in the compression check: 4.7 and 6.0.

**Crowded starts.** Without a cap, a three-body term like this one can put its weight where electrons crowd together, and ordinary chains never see it. So we started 126 chains from crowded or spin-separated configurations (all electrons squeezed, a dense clump, spins in separate layers, one spin squeezed). All of them relaxed to the ordinary state: 593287.9 +- 69.7 microhartree per electron from crowded starts and 593308.6 +- 65.7 from ordinary ones, in short runs. 60 more chains started with a single dense cluster of 6 to 30 electrons, and all of those clusters dissolved.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the submission.

Code and weights: https://github.com/jjoshua2/open-problems/tree/55e1dfdccf409000d013976222a5f372ea485c4d/research/heg3d-cubes/claude-q14/entries/sc_246_P_123_123_1
