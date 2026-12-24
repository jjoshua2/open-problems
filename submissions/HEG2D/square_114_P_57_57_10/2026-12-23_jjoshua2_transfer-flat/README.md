# HEG2D/square_114_P_57_57_10: refitted size-transfer Slater-Jastrow-backflow state

**Update.** This entry first gave -0.08527577 +- 0.00005838 Ha per electron. Direct sampling puts that state at -0.08516752 +- 0.00000817. The entry now carries a refitted, lower state.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair, charge-shell and spin-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 78 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for same and opposite spin. The exponent of each electron, w, enters as c tanh(w / c) with c = 0.5, so it stays bounded for each electron, however crowded the configuration.

The displacement cost of the old layer is now zero. The fit used the linear method over 5 rounds of 6,400 to 20,480 samples each, chosen on held-out chains.

## Measurement

Our own sampler, not the official verifier: -85357.92 +- 2.68 microhartree per electron, from two runs with new seeds (-85356.66 +- 3.81 and -85359.15 +- 3.77), 64 chains and 20,480 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.000 or less. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is 1127.9 microhartree per electron below the listed variational value, -0.0842300 +- 0.0000150 (Tanatar and Ceperley, 1989).

**Checks.** The verifier's antisymmetry and twist gates pass on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to 0.092 microhartree per electron. Its 20 compression maps, in our own code, all pass on 512 samples. In our own crowding test, 108 chains started with a tight cluster of 3 to 45 electrons in an otherwise ordinary configuration, and every cluster dissolved. The two forms of the kinetic energy differ by 110 +- 43 and -13 +- 44 microhartree per electron in the two runs, at most 2.6 standard errors (the verifier warns at 3). The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is -8 +- 25.

**Not done.** No full verifier run.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/be332f1d84ca2991d77890f9b53366adef2f8670/research/heg2d-ladder/claude-refits/refit-114b10
