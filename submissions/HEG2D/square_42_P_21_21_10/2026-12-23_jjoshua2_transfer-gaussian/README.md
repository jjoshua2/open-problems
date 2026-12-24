# HEG2D/square_42_P_21_21_10: refitted size-transfer Slater-Jastrow-backflow state

**Update.** The earlier version of this entry gave -0.08560070 +- 0.00000245 Ha per electron. That number stands. Its three-electron term could hold tight clusters of electrons together, but at a weight far too small to matter. The entry now carries a state in which the term is limited for each electron, refitted and measured again.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair, charge-shell and spin-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 78 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for same and opposite spin. The exponent of each electron, w, enters as c tanh(w / c) with c = 0.5, so it stays bounded for each electron, however crowded the configuration.

The displacement cost of the old layer is now zero. The fit used the linear method, starting from the earlier refitted coefficients and with the limit in place, over 2 more rounds of 20,480 samples each, chosen on held-out chains.

## Measurement

Our own sampler, not the official verifier: -85609.20 +- 2.48 microhartree per electron, from two runs with new seeds (-85611.29 +- 3.46 and -85606.98 +- 3.56), 64 chains and 61,440 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.000 or less. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is 166.7 microhartree per electron below the listed variational value, -0.0854425 +- 0.0000008 (the listed Slater-Jastrow-backflow entry by patunz).

**Checks.** The verifier's antisymmetry and twist gates pass on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to 0.05 microhartree per electron. Its 20 compression maps, in our own code, all pass on 512 samples. In our own crowding test, 84 chains started with a tight cluster of 3 to 22 electrons in an otherwise ordinary configuration, and every cluster dissolved. The two forms of the kinetic energy differ by -46 +- 41 and 2 +- 32 microhartree per electron in the two runs. The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is -46 +- 26.

**Not done.** No full verifier run.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/ecb63cc928e55d5a86a9a6aeced514326b6e9015/research/heg2d-ladder/claude-refits/refit-42b10
