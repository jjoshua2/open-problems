# HEG2D/square_57_P_57_0_10: refitted size-transfer Slater-Jastrow-backflow state

**Update.** This entry first gave -0.08446228 +- 0.00006020 Ha per electron. Direct sampling puts that state at -0.08454666 +- 0.00000483. The entry now carries a refitted, lower state.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair and charge-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 21 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for electrons of one spin.

The displacement cost of the old layer is now zero. The fit used the linear method over 3 rounds of 10,240 to 20,480 samples each, chosen on held-out chains.

## Measurement

Our own sampler, not the official verifier: -84598.54 +- 2.06 microhartree per electron, from two runs with new seeds (-84594.36 +- 2.97 and -84602.43 +- 2.86), 64 chains and 40,960 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.000 or less. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is 698.5 microhartree per electron below the listed variational value, -0.0839000 +- 0.0000500 (Tanatar and Ceperley, 1989).

**Checks.** The verifier's antisymmetry and twist gates pass on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to 0.026 microhartree per electron. Its 20 compression maps, in our own code, all pass on 512 samples. In our own crowding test, 96 chains started with a tight cluster of 3 to 30 electrons in an otherwise ordinary configuration, and every cluster dissolved. The two forms of the kinetic energy differ by 59 +- 59 and 0 +- 108 microhartree per electron in the two runs. The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is -12 +- 37.

**Not done.** No full verifier run.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/bc6e0f1ad21e2f312aca60b3de92988d229f0164/research/heg2d-ladder/claude-refits/refit-57p10
