# HEG2D/square_113_P_113_0_40: refitted size-transfer Slater-Jastrow-backflow state

**New entry.** No variational entry from this team existed for this cell; the listed value is -0.02435550 +- 0.00000200 Ha per electron. The state was seeded from the refitted 69-electron rs=40 polarized state (same density, size transfer) and refitted at 113 electrons, rs=40.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair and charge-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 21 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for electrons of one spin. The exponent of each electron, w, enters as c tanh(w / c) with c = 0.5, so a crowd of electrons cannot collect weight.

The displacement cost of the old layer is now zero. The fit used the linear method over 2 rounds of 1,280 to 1,920 samples each, chosen on held-out chains.

## Measurement

Our own sampler, not the official verifier: -24414.24 +- 0.83 microhartree per electron, from two runs with new seeds (-24414.74 +- 1.07 and -24413.50 +- 1.30), 32 chains and 640 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.005 or less. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is 58.7 microhartree per electron below the listed variational value, -0.0243555 +- 0.0000020 (the listed variational row for square_113_P_113_0_40).

**Checks.** The verifier's antisymmetry and twist gates pass on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to 0.003 microhartree per electron. Its 20 compression maps, in our own code, all pass on 256 samples. In our own crowding test, 108 chains started with a tight cluster of 3 to 45 electrons in an otherwise ordinary configuration, and every cluster dissolved. The two forms of the kinetic energy differ by 18 +- 18 and 19 +- 20 microhartree per electron in the two runs. The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is 12 +- 11.

**Not done.** No full verifier run and no verifier light score; the energy above is our own direct sampling, and maintainer re-measurement decides.

## AI involvement

AI systems (incl. Muse Spark, under the account owner's direction) built, fitted and measured the state, and wrote this text. A person approved the submission.

Code and weights: https://github.com/jjoshua2/open-problems/tree/05bdbac588e3fd16e573b7054def67610e0c2409/research/heg2d-ladder/claude-refits/refit-113p40
