# HEG2D/square_69_P_69_0_40: refitted size-transfer Slater-Jastrow-backflow state

**Update.** This entry first gave -0.02440922 +- 0.00000647 Ha per electron. Direct sampling puts that state at -0.02440978 +- 0.00000084. The entry now carries a refitted, lower state.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair and charge-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 21 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for electrons of one spin. The exponent of each electron, w, enters as c tanh(w / c) with c = 0.5, so it stays bounded for each electron, however crowded the configuration.

The displacement cost of the old layer is now zero. The fit used the linear method over 4 rounds of 7,680 to 12,800 samples each, chosen on held-out chains.

## Measurement

Our own sampler, not the official verifier: -24432.48 +- 0.18 microhartree per electron, from two runs with new seeds (-24432.36 +- 0.25 and -24432.61 +- 0.26), 64 chains and 30,720 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.001 or less. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is 57.0 microhartree per electron below the listed variational value, -0.0243755 +- 0.0000020 (Tanatar and Ceperley, 1989).

**Checks.** The verifier's antisymmetry and twist gates pass on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to 0.003 microhartree per electron. Its 20 compression maps, in our own code, all pass on 512 samples. In our own crowding test, 96 chains started with a tight cluster of 3 to 30 electrons in an otherwise ordinary configuration, and every cluster dissolved. The two forms of the kinetic energy differ by 2 +- 4 and 1 +- 4 microhartree per electron in the two runs. The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is -2 +- 2.

**Not done.** No full verifier run.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/78cefc1486883c77286fc2815cf30513f53aaa41/research/heg2d-ladder/claude-refits/refit-69p40
