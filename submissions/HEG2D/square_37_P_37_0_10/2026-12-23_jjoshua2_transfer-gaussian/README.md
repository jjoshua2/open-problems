# HEG2D/square_37_P_37_0_10: refitted size-transfer Slater-Jastrow-backflow state

**Update.** This entry first gave -0.08483371 +- 0.00003585 Ha per electron. Direct sampling puts that state at -0.08485797 +- 0.00000376. The entry now carries a refitted, lower state.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair and charge-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 21 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for electrons of one spin.

The displacement cost of the old layer is now zero. The fit used the linear method over 2 rounds of 15,360 samples each, chosen on held-out chains.

## Measurement

Our own sampler, not the official verifier: -84896.31 +- 1.06 microhartree per electron, from two runs with new seeds (-84893.79 +- 1.70 and -84897.92 +- 1.35), 64 chains and 61,440 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.000 or less. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is 255.1 microhartree per electron below the listed variational value, -0.0846412 +- 0.0000017 (the listed Slater-Jastrow-backflow entry by patunz).

**Checks.** The verifier's antisymmetry and twist gates pass on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to 0.026 microhartree per electron. Its 20 compression maps, in our own code, all pass on 512 samples. The two forms of the kinetic energy differ by 164 +- 41 and 7 +- 48 microhartree per electron in the two runs, at most 4.0 standard errors (the verifier warns at 3). The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is -2 +- 33.

**Not done.** No full verifier run.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/a92dc8f7e1480918b2916366306388ec16c24c41/research/heg2d-ladder/claude-refits/refit-37p10
