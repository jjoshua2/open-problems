# HEG2D/square_114_P_57_57_5: refitted size-transfer Slater-Jastrow-backflow state

**Update.** This entry first gave -0.14846654 +- 0.00029806 Ha per electron. Direct sampling puts that state at -0.14859296 +- 0.00002356. The entry now carries a refitted, lower state.

**State.** A Slater-Jastrow-backflow state carried over from smaller cells, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair, charge-shell and spin-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 78 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for same and opposite spin.

The displacement cost of the old layer is now zero. The fit used the linear method over 5 rounds of about 5,000 to 10,000 samples each, chosen on held-out chains.

## Measurement

Our own sampler, not the official verifier: -149453.55 +- 9.71 microhartree per electron, from two runs with new seeds (-149462.87 +- 14.20 and -149445.37 +- 13.31), 64 chains and 20,480 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.000 in both, and samples are nearly independent. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is 2603.5 microhartree per electron below the listed variational value, -0.14685 +- 0.00005 (Tanatar and Ceperley, 1989).

**Checks.** The verifier's antisymmetry and twist gates pass on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to 0.3 microhartree per electron (2 parts per million, the finite-difference step). Its 20 compression maps, in our own code, all pass on 512 samples.

**Not done.** No full verifier run: 65,536 samples need about 7.5 million evaluations of this state, which would take days on our 4 CPU cores. The two forms of the kinetic energy differ by 382 +- 155 and 252 +- 232 microhartree per electron in the two runs. The verifier warns at 3 standard errors, so this is close to its warning level.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/d9ec89a5a0d96cf85995e79f689ad7b752760489/research/heg2d-ladder/claude-n07/refit-114b5
