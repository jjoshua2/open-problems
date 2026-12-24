# HEG3D/sc_66_P_33_33_10: Slater-Jastrow-backflow with long-range backflow and a three-body factor

**Update.** This entry first held a smaller state with -53772.6 +- 14.8 microhartree per electron. It now holds a new state, fitted from another cell of ours, with 170 microhartree per electron less.

**State.** Plane-wave determinants of backflow coordinates times a Jastrow factor, for 33+33 electrons in the simple cubic cell at the Gamma point:

- pair terms and backflow for same and opposite spin, polynomials cut off smoothly at half the cell, with the exact contact slopes. The like-spin backflow has zero slope at contact, so it doesn't spoil the cusp;
- plane-wave backflow: each electron also moves by a sum over the first 8 shells of G times sin(G.r), over all other electrons, with one coefficient per shell for the charge and one for the spin. It carries the part of the backflow beyond half the cell;
- plane-wave terms on the first 8 shells for the charge density and for the spin density;
- a three-body term: products of eight vectors per electron, each a sum over neighbors (four radial shapes, same and opposite spin), 36 coefficients. Each electron's term is capped at 2 by a tanh.

99 free numbers. The fit used stochastic reconfiguration on 800 walkers and started from the state of another cell of ours. The Slater-Jastrow-backflow form follows patunz/qmbl-heg2d (Apache-2.0). The code is an independent implementation.

## Measurement

**-53942.9 +- 1.1 microhartree per electron**, from three runs made after the fit:

| run | moves | samples | energy | split R-hat |
|---|---|---:|---:|---:|
| 1 | all electrons | 131072 | -53942.9 +- 1.5 | 1.0035 |
| 2 | one electron | 65536 | -53944.1 +- 2.3 | 1.0079 |

The runs differ by 0.4 combined standard errors. An earlier all-electron run of 65536 samples gave -53942.0 +- 2.0 and failed one check, thermalisation: its two halves differed by 3.38 standard errors. Run 1 here repeats it with a new seed and 131072 samples, and passes. The energy above averages all three. The listed variational value is -53185.0 +- 10.0 (Kwon, Ceperley and Martin, 1998, Slater-Jastrow). This state is 758 microhartree per electron lower. The listed projected value is -53728.0 +- 3.5 (fixed-node diffusion with Slater-Jastrow nodes, Fantoni, 2013). This state is 215 microhartree per electron lower. A projected value is no strict bound for this comparison: its nodes are those of a state without backflow, and backflow moves them.

**How it was measured.** This is not an official verifier run. We called the verifier's own evaluate() for the electron gas (v1.14.3), with its statistics and its checks of the state, and ran the inner loops in our own CPU code: the same Metropolis moves and the local energy. Our local energy matches the verifier's to 1e-9 relative on test configurations, and the packaged state.py returns the sampler's log|psi| to 1e-12. One difference: run 2 was warmed up for 300 sweeps, where the verifier uses 2000. The check of two kinetic-energy codes used 256 samples.

**Checks.** No gate failed. Warnings: run 1: tails; run 2: tails (a tail-index warning means that the local energy has rare large values next to nodes). Kinetic energy from the Laplacian against the gradient: 0.8 and 0.6 standard errors apart. Largest B in the compression check: 5.7 and 5.7.

**Crowded starts.** Without a cap, a three-body term like this one can put its weight where electrons crowd together, and ordinary chains never see it. So we started 126 chains from crowded or spin-separated configurations (all electrons squeezed, a dense clump, spins in separate layers, one spin squeezed). All of them relaxed to the ordinary state: -53939.2 +- 6.0 microhartree per electron from crowded starts and -53939.5 +- 6.1 from ordinary ones, in short runs. 60 more chains started with a single dense cluster of 6 to 30 electrons, and all of those clusters dissolved.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the submission.

Code and weights: https://github.com/jjoshua2/open-problems/tree/569560e66e4291f938e93f0212bc83f2dbd10a4e/research/heg3d-cubes/claude-q14/longrange/entries/sc_66_P_33_33_10
