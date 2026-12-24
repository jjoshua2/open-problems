# HEG3D/sc_114_P_57_57_2: Slater-Jastrow-backflow with long-range backflow and a three-body factor

**Update.** This entry first held a smaller state with 4976.9 +- 227.9 microhartree per electron. It now holds a new state, fitted from another cell of ours, with 545 microhartree per electron less.

**State.** Plane-wave determinants of backflow coordinates times a Jastrow factor, for 57+57 electrons in the simple cubic cell at the Gamma point:

- pair terms and backflow for same and opposite spin, polynomials cut off smoothly at half the cell, with the exact contact slopes. The like-spin backflow has zero slope at contact, so it doesn't spoil the cusp;
- plane-wave backflow: each electron also moves by a sum over the first 8 shells of G times sin(G.r), over all other electrons, with one coefficient per shell for the charge and one for the spin. It carries the part of the backflow beyond half the cell;
- plane-wave terms on the first 8 shells for the charge density and for the spin density;
- a three-body term: products of eight vectors per electron, each a sum over neighbors (four radial shapes, same and opposite spin), 36 coefficients. Each electron's term is capped at 2 by a tanh.

99 free numbers. The fit used stochastic reconfiguration on 400 to 600 walkers and started from the state of another cell of ours. The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (Apache-2.0). The code is an independent implementation.

## Measurement

**4432.0 +- 7.2 microhartree per electron**, from two runs made after the fit:

| run | moves | samples | energy | split R-hat |
|---|---|---:|---:|---:|
| 1 | all electrons | 65536 | 4442.3 +- 10.3 | 1.0057 |
| 2 | one electron | 65536 | 4422.4 +- 10.0 | 1.0064 |

The runs differ by 1.4 combined standard errors. No variational value is listed. The listed projected value is 4870.0 +- 60.0 (projected auxiliary-field Monte Carlo in a finite basis, Lee, Malone and Morales, 2019). This state is 438 microhartree per electron lower. A projected value is no strict bound for this comparison: it carries the error of its basis and of its constraint.

**How it was measured.** This is not an official verifier run. We called the verifier's own evaluate() for the electron gas (v1.14.3), with its statistics and its checks of the state, and ran the inner loops in our own CPU code: the same Metropolis moves and the local energy. Our local energy matches the verifier's to 1e-9 relative on test configurations, and the packaged state.py returns the sampler's log|psi| to 1e-12. One difference: run 2 was warmed up for 300 sweeps, where the verifier uses 2280. The check of two kinetic-energy codes used 64 samples (the verifier uses 256).

**Checks.** No gate failed. Warnings: run 1: tails; run 2: tails (a tail-index warning means that the local energy has rare large values next to nodes). Kinetic energy from the Laplacian against the gradient: 0.0 and 2.5 standard errors apart. Largest B in the compression check: 7.5 and 5.1.

**Crowded starts.** Without a cap, a three-body term like this one can put its weight where electrons crowd together, and ordinary chains never see it. So we started 126 chains from crowded or spin-separated configurations (all electrons squeezed, a dense clump, spins in separate layers, one spin squeezed). All of them relaxed to the ordinary state: 4476.2 +- 36.2 microhartree per electron from crowded starts and 4401.0 +- 35.8 from ordinary ones, in short runs. 60 more chains started with a single dense cluster of 6 to 30 electrons, and all of those clusters dissolved.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the submission.

Code and weights: https://github.com/jjoshua2/open-problems/tree/569560e66e4291f938e93f0212bc83f2dbd10a4e/research/heg3d-cubes/claude-q14/longrange/entries/sc_114_P_57_57_2
