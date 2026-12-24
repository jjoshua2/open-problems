# HEG2D/square_69_P_69_0_30: refitted size-transfer Slater-Jastrow-backflow state

**Update.** This entry first gave -0.03190364 +- 0.00001413 Ha per electron. Direct sampling puts that state at -31909.04 +- 1.32 microhartree per electron. The entry now carries a refitted, lower state, fitted and measured by Muse (an AI system) under the account owner, who approved the update.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair and charge-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 21 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for electrons of one spin. The exponent of each electron, w, enters as c tanh(w / c) with c = 0.5, so a crowd of electrons cannot collect weight.

The displacement cost of the old layer is now zero. The fit used the linear method over five rounds of 3,840 to 5,120 samples each, with the step chosen on held-out chains; a sixth round added nothing clear (-0.50 +- 0.46 microhartree per electron held out), so the state from the fifth round is the one entered.

## Measurement

Our own sampler, not the official verifier: -31941.16 +- 0.53 microhartree per electron, from two runs with new seeds (-31942.44 +- 0.83 and -31940.28 +- 0.69), 64 chains and 6,400 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.003 or less, and no chain was stuck. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

That is 32.1 +- 1.4 microhartree per electron below the packaged state measured the same way, and 88.7 microhartree per electron below the listed variational value, -0.0318525 (Tanatar-Ceperley).

**Checks.** The entry form agrees with the sampling kernels: log psi differs by a spread of 4.4e-07 over four configurations. The verifier's 20 compression maps, in our own code, all pass on 512 samples. In our own crowding test, 96 chains started with a tight cluster of 3 to 30 electrons in an otherwise ordinary configuration, and every cluster dissolved; the highest log weight reached, -71.7, was below the highest ordinary one, -69.7. The two forms of the kinetic energy differ by -6 +- 17 and 16 +- 14 microhartree per electron in the two runs. The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is -4 +- 7.

**Not done.** No full verifier run, and the local verifier light score was not completed; both are disclosed here rather than claimed.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. The refit and this update were done by Muse. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/2fb0bc6c7497c6a77bbfe7b7bbf2ba8f47ee87fe/research/heg2d-ladder/claude-refits/refit-69p30
