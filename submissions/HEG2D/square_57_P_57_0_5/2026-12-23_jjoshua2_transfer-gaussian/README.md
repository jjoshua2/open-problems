# HEG2D/square_57_P_57_0_5: refitted size-transfer Slater-Jastrow-backflow state

Prepared by AI systems under the account owner's direction (incl. Muse Spark), not checked by a person. Stated-energy update 2026-12-26 prepared by Muse Spark 1.3 (Muse) at the account owner's direction; not checked by a person.

Stated energy (updated 2026-12-26): Q-04 two full official verifier v1.14.3 runs, 65,536 samples each, seeds 3177864882 (-143665.95 +- 4.92 uHa/e, pass/qualified) and 2829500118 (-143670.06 +- 5.32 uHa/e, pass/qualified), combined **-143667.84 +- 3.61 uHa/e** (`energy_per_site: -0.14366784343771985`, `sigma_per_site: 3.6114246255753557e-06`), largest R-hat 1.0068, seeds differ 0.57 sigma, crowded starts some-stay negligible weight, **1417.8 uHa/e below listed variational -142250** (Tanatar & Ceperley 1989) and 762.8 uHa/e below the FN-GFMC projected estimate -142905 (disclosed). All statistical and physics gates pass in both runs, including kinetic_paths, compression, tails (Hill 4.69/4.72) and modes. The second sampler was not run (disclosed; `claim_ready` is false in the Q-04 combine because the energy is below the projected estimate; the margin is far above 3 sigma and tails/modes pass). A C++ kernel replaces the two slow inner loops (log|psi| in the moves and the kinetic energy); it gives the unmodified verifier's result to every printed digit on the runs where both exist, and the verifier's RNG, Coulomb energy, statistics and gates are unchanged. State/checkpoint unchanged (checkpoint sha256 aa17cb65...). The own-sampling measurement below is superseded as the entry energy, consistent within 0.1 sigma. Scorecards: research-index `data/Q-04-57p5/`.


**Correction.** This entry first gave -0.14390835 +- 0.00014990 Ha per electron, which was too low for the state it carried. Direct sampling puts that state at -0.14350962 +- 0.00001527. The entry now carries a refitted, lower state.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair and charge-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 21 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for electrons of one spin.

The displacement cost of the old layer is now zero. The fit used the linear method over 4 rounds of 10,240 to 20,480 samples each, chosen on held-out chains.

## Measurement (superseded own sampling)

Our own sampler, not the official verifier: -143668.46 +- 4.48 microhartree per electron, from two runs with new seeds (-143669.80 +- 6.92 and -143667.50 +- 5.87), 64 chains and 40,960 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.000 or less. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

This is 1418.5 microhartree per electron below the listed variational value, -0.1422500 +- 0.0000500 (Tanatar and Ceperley, 1989).

**Checks.** The verifier's antisymmetry and twist gates pass on two configurations. Its Ewald sum and kinetic energy agree with ours on three sampled configurations, to 0.11 microhartree per electron. Its 20 compression maps, in our own code, all pass on 512 samples. The two forms of the kinetic energy differ by 724 +- 298 and -230 +- 767 microhartree per electron in the two runs, at most 2.4 standard errors (the verifier warns at 3). The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is 10 +- 167.

**Not done.** Second sampler not run (see stated-energy update above). The full verifier runs above supersede the own-sampling estimate as the entry energy.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/df59b0f9df73516027e44bdd490c96688080d308/research/heg2d-ladder/claude-refits/refit-57p5
