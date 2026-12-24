# HEG2D/square_113_P_113_0_20: refitted size-transfer Slater-Jastrow-backflow state

**Update.** This entry first gave -0.04613128 +- 0.00003063 Ha per electron. Direct sampling puts that state at -0.04613091 +- 0.00000383. The entry now carries a refitted, lower state.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair and charge-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 21 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for electrons of one spin. The exponent of each electron, w, enters as c tanh(w / c) with c = 0.5, so a crowd of electrons cannot collect weight.

The displacement cost of the old layer is now zero. The fit used the linear method over 3 rounds of 3,720 to 7,680 samples each, chosen on held-out chains; a fourth round (7,560 samples, held-out gain -0.33 +- 0.14) added nothing clear, so the third-round state is carried. Warmup was 60 trajectories and 2 trajectories between measurements, on 2 CPU cores.

## Measurement

Our own sampler, not the official verifier: -46225.36 +- 0.84 microhartree per electron, from two runs with new seeds (-46225.89 +- 1.00 and -46224.10 +- 1.56), 64 chains and 7,680 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.008 or less. This is 94.4 +- 3.9 microhartree per electron below the packaged state measured directly with the same sampler. One walker in the first run has a lag-4 repeated log weight at two time points; it is not frozen, and excluding it shifts that run's mean by 0.14 microhartree per electron. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is 195.4 microhartree per electron below the listed variational value, -0.0460300 +- 0.0000050 (Tanatar-Ceperley 1989 VMC SJ, the single listed row; no patunz/modern row).

**Checks.** The verifier's antisymmetry and twist gates pass on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to 0.023 microhartree per electron. Its 20 compression maps, in our own code, all pass on 504 samples. In our own crowding test, 108 chains started with a tight cluster of 3 to 45 electrons in an otherwise ordinary configuration, and every cluster dissolved. The two forms of the kinetic energy differ by 18 +- 36 and 47 +- 37 microhartree per electron in the two runs. The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is 12 +- 18.

**Not done.** No full verifier run and no verifier light score; the energy above is our own direct sampling, and maintainer re-measurement decides.

## AI involvement

AI systems (incl. Muse Spark, under the account owner's direction) built, fitted and measured the state, and wrote this text. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/ffe3b3b8c6162da606608d3947faa01f864df243/research/heg2d-ladder/claude-refits/refit-113p20
