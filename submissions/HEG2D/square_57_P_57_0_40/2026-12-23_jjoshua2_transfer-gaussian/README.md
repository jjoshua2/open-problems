# HEG2D/square_57_P_57_0_40: refitted size-transfer Slater-Jastrow-backflow state

**Update.** This entry first gave -0.02441726 +- 0.00000903 Ha per electron. Direct sampling puts that state at -0.02440231 +- 0.00000072. The entry now carries a refitted, lower state.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair and charge-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 21 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for electrons of one spin. The exponent of each electron, w, enters as c tanh(w / c) with c = 0.5, so it stays bounded for each electron, however crowded the configuration.

The displacement cost of the old layer is now zero. The fit used the linear method over 4 rounds of 10,080 to 20,480 samples each, chosen on held-out chains.

## Measurement (own sampler, superseded as entry energy)

Our own sampler, not the official verifier: -24426.24 +- 0.24 microhartree per electron, from two runs with new seeds (-24426.35 +- 0.33 and -24426.10 +- 0.36), 64 chains and 40,960 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.000 or less. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is 66.2 microhartree per electron below the listed variational value, -0.0243600 +- 0.0000050 (Tanatar and Ceperley, 1989).

**Checks.** The verifier's antisymmetry and twist gates pass on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to 0.001 microhartree per electron. Its 20 compression maps, in our own code, all pass on 512 samples. In our own crowding test, 96 chains started with a tight cluster of 3 to 30 electrons in an otherwise ordinary configuration, and every cluster dissolved. The two forms of the kinetic energy differ by -3 +- 4 and 2 +- 3 microhartree per electron in the two runs. The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is -4 +- 2.


## Verifier measurement (2026-12-26 update)

Entry energy is from the official verifier code only (op_verify.py / qrec_verify v1.14.3, unmodified; Q-04 runs), not our own sampler. Two full runs, 65,536 samples each, seeds 2348977193 and 3798032450: -24425.60 +- 0.42 and -24425.38 +- 0.41 microhartree per electron, both status warn, qualified True, agreeing within 0.39 combined sigma. Combined: **-24425.49 +- 0.29 microhartree per electron** (-0.02442549 +- 0.00000029 Ha/e), 65.5 below the listed variational -24360.0 +- 5.0, and 5.0 below the listed FN-GFMC projected -24420.5 (disclosed). Gates: rhat warn (1.0125/1.0108); seed 2348977193 tails warn (Hill 2.74) and modes warn (weight 0.159), other gates pass; all physics gates pass in both runs including kinetic_paths, kinetic_estimators, compression, continuity, antisymmetry and twist. Smoothness pre-screen: pair/backflow terms carry (r-Lc)^3 cutoffs, shell terms are cosines, three-electron exponent is capped c*tanh(w/c) -- no minimum-image kink. Checkpoint SHA-256 verified against metadata. No score --second run (tiered rule: margin >>3 sigma; tails/modes warn in one seed disclosed above). Own-sampler -24426.24 +- 0.24 below is superseded as the entry energy. State and checkpoint unchanged; Muse Spark 1.3 (Muse) prepared this verifier-energy update at the account owner's direction.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/fea699b7f28aa658ae493461d02fa07c48c1d61e/research/heg2d-ladder/claude-refits/refit-57p40
