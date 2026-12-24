# HEG2D/square_114_P_57_57_50: refitted size-transfer Slater-Jastrow-backflow state

**Correction.** The earlier version of this entry gave -0.01977115 +- 0.00000023 Ha per electron, and that number should not be used. Its three-electron term let tight clusters of about 17 electrons carry more weight than ordinary configurations. Our chains, and the verifier's compression check in our own code, never reached such clusters, so the number described only the ordinary part of the state. The entry now carries a state in which the term is limited for each electron, refitted and measured again.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair, charge-shell and spin-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 78 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for same and opposite spin. The exponent of each electron, w, enters as c tanh(w / c) with c = 0.5, so it stays bounded for each electron, however crowded the configuration.

The displacement cost of the old layer is now zero. The fit used the linear method, starting from the earlier refitted coefficients and with the limit in place, over 4 more rounds of 10,240 samples each, chosen on held-out chains.

## Measurement

Our own sampler, not the official verifier: -19772.36 +- 0.20 microhartree per electron, from two runs with new seeds (-19772.35 +- 0.31 and -19772.37 +- 0.26), 64 chains and 20,480 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.001 or less. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is 124.4 microhartree per electron below the listed variational value, -0.0196480 +- 0.0000020 (Tanatar and Ceperley, 1989).

**Checks.** The verifier's antisymmetry and twist gates pass on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to 0.005 microhartree per electron. Its 20 compression maps, in our own code, all pass on 512 samples. In our own crowding test, 108 chains started with a tight cluster of 3 to 45 electrons in an otherwise ordinary configuration, and none reached a weight above the ordinary range, though 12 clusters stayed together at far lower weight. The two forms of the kinetic energy differ by 4 +- 3 and -1 +- 3 microhartree per electron in the two runs. The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is 0 +- 2.

**Not done.** No full verifier run.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/8b0477246a36728f6fc5ab1d862693f05bf64554/research/heg2d-ladder/claude-refits/refit-114b50
