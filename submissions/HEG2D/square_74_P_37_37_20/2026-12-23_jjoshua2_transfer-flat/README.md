# HEG2D/square_74_P_37_37_20: refitted size-transfer Slater-Jastrow-backflow state

**Update.** This entry first gave -0.04629463 +- 0.00001669 Ha per electron, for a state whose map layer was applied twice. The entry now carries a refitted state with a single layer. Reweighted on 3,000 samples of the new state, the old one is 22.5 +- 5.0 microhartree per electron higher.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair, charge-shell and spin-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 78 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for same and opposite spin. The exponent of each electron, w, enters as c tanh(w / c) with c = 0.5, so it stays bounded for each electron, however crowded the configuration.

The displacement cost of the old layer is now zero. The fit used the linear method over 4 rounds of 7,680 to 12,800 samples each, chosen on held-out chains.

## Measurement

Our own sampler, not the official verifier: -46295.52 +- 0.67 microhartree per electron, from two runs with new seeds (-46296.78 +- 0.99 and -46294.41 +- 0.92), 64 chains and 30,720 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.000 or less. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is 450.5 microhartree per electron below the listed variational value, -0.0458450 +- 0.0000050 (Tanatar and Ceperley, 1989).

**Checks.** The verifier's antisymmetry and twist gates pass on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to 0.012 microhartree per electron. Its 20 compression maps, in our own code, all pass on 512 samples. In our own crowding test, 96 chains started with a tight cluster of 3 to 30 electrons in an otherwise ordinary configuration, and every cluster dissolved. The two forms of the kinetic energy differ by -22 +- 14 and 27 +- 10 microhartree per electron in the two runs, at most 2.6 standard errors (the verifier warns at 3). The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is -11 +- 7.

**Not done.** No full verifier run.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/14bf3abdb853636730a6103436f5e2b2b75d87ef/research/heg2d-ladder/claude-refits/refit-74b20
