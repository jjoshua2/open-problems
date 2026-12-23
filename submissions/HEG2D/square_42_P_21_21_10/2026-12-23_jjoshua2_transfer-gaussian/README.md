# HEG2D/square_42_P_21_21_10: refitted size-transfer Slater-Jastrow-backflow state

**Update.** This entry first gave -0.08552500 +- 0.00003122 Ha per electron. Direct sampling puts that state at -0.08546103 +- 0.00000846. The entry now carries a refitted, lower state.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair, charge-shell and spin-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 78 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for same and opposite spin.

The displacement cost of the old layer is now zero. The fit used the linear method over 2 rounds of 15,360 samples each, chosen on held-out chains.

## Measurement

Our own sampler, not the official verifier: -85600.70 +- 2.45 microhartree per electron, from two runs with new seeds (-85602.16 +- 3.57 and -85599.39 +- 3.37), 64 chains and 61,440 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.000 or less. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is 158.2 microhartree per electron below the listed variational value, -0.0854425 +- 0.0000008 (the listed Slater-Jastrow-backflow entry by patunz).

**Checks.** The verifier's antisymmetry and twist gates pass on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to 0.054 microhartree per electron. Its 20 compression maps, in our own code, all pass on 512 samples. The two forms of the kinetic energy differ by 46 +- 34 and -1 +- 38 microhartree per electron in the two runs. The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is -29 +- 22.

**Not done.** No full verifier run.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/6c3c1d4e3b26a06f7b355ea098964dfa8bc04a83/research/heg2d-ladder/claude-refits/refit-42b10
