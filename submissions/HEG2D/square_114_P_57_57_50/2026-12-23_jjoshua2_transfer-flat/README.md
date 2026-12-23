# HEG2D/square_114_P_57_57_50: refitted size-transfer Slater-Jastrow-backflow state

**Correction.** This entry first gave -0.01973631 +- 0.00001097 Ha per electron, which was too low for the state it carried. Direct sampling puts that state at -0.01971411 +- 0.00000055. The entry now carries a refitted, lower state.

**State.** A Slater-Jastrow-backflow state carried over from smaller cells, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair, charge-shell and spin-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 78 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for same and opposite spin.

The displacement cost of the old layer is now zero. The fit used the linear method over 4 rounds of about 5,000 to 10,000 samples each, chosen on held-out chains.

## Measurement

Our own sampler, not the official verifier: -19771.15 +- 0.23 microhartree per electron, from two runs with new seeds (-19770.99 +- 0.34 and -19771.27 +- 0.31), 64 chains and 20,480 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.001 in both, and samples are nearly independent. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is 123.2 microhartree per electron below the listed variational value, -0.019648 +- 0.000002 (Tanatar and Ceperley, 1989).

**Checks.** The verifier's antisymmetry and twist gates pass on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to 0.007 microhartree per electron. Its 20 compression maps, in our own code, all pass on 512 samples.

**Not done.** No full verifier run: 65,536 samples need about 7.5 million evaluations of this state, which would take days on our 4 CPU cores. The first half of each run lies about 1.0 +- 0.5 below the second half, so a drift of up to about 1 microhartree per electron is not excluded.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/d9ec89a5a0d96cf85995e79f689ad7b752760489/research/heg2d-ladder/claude-n07/refit-114b50
