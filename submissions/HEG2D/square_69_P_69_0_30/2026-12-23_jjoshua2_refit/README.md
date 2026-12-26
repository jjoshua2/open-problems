# HEG2D/square_69_P_69_0_30: refitted size-transfer Slater-Jastrow-backflow state

**Update.** This entry first gave -0.03190364 +- 0.00001413 Ha per electron. Direct sampling puts that state at -31909.04 +- 1.32 microhartree per electron. The entry now carries a refitted, lower state, fitted and measured by Muse (an AI system) under the account owner, who approved the update.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density:

- the pair and charge-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before;
- a three-electron term with 21 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for electrons of one spin. The exponent of each electron, w, enters as c tanh(w / c) with c = 0.5, so a crowd of electrons cannot collect weight.

The displacement cost of the old layer is now zero. The fit used the linear method over five rounds of 3,840 to 5,120 samples each, with the step chosen on held-out chains; a sixth round added nothing clear (-0.50 +- 0.46 microhartree per electron held out), so the state from the fifth round is the one entered.

## Measurement

Official verifier (Q-04, op_verify.py/qrec_verify v1.14.3), two full runs of 65,536 samples each, seeds 745233511 and 3237226374: -31942.10 +- 0.38 and -31941.70 +- 0.42 microhartree per electron, both warn/qualified, combined **-31941.92 +- 0.28 microhartree per electron**. Largest split R-hat 1.0118 (warn); tails (Hill 3.87/3.40) and modes pass; all physics gates pass, including kinetic_paths and compression; claim_ready true in the Q-04 combine. The second sampler was not run (margin far above 3 sigma; disclosed). A fast inner-loop kernel was used as in the Q-04 scorecards (kernel_check max relative kinetic difference ~1.3e-07; verifier RNG, Coulomb, statistics and gates unchanged). Scorecards: research-index `data/Q-04-69p30/`. Stated energy updated 2026-12-26 by Muse Spark 1.3 (Muse); state and checkpoint unchanged (sha256 f89f6d10...).

That is 89.4 microhartree per electron below the listed variational value, -0.0318525 (Tanatar-Ceperley).

Our own sampler earlier gave -31941.16 +- 0.53 microhartree per electron, from two runs with new seeds (-31942.44 +- 0.83 and -31940.28 +- 0.69), 64 chains and 6,400 samples each, 32.1 +- 1.4 below the packaged state measured the same way. That estimate is superseded as the entry energy by the verifier runs above and is consistent with them within 1.3 sigma.

**Checks.** The entry form agrees with the sampling kernels: log psi differs by a spread of 4.4e-07 over four configurations. The verifier's 20 compression maps, in our own code, all pass on 512 samples. In our own crowding test, 96 chains started with a tight cluster of 3 to 30 electrons in an otherwise ordinary configuration, and every cluster dissolved; the highest log weight reached, -71.7, was below the highest ordinary one, -69.7. The two forms of the kinetic energy differ by -6 +- 17 and 16 +- 14 microhartree per electron in the two runs. The gradient form has a long tail near the nodes, which short runs miss. With that tail summed from its power law, the difference over both runs is -4 +- 7.

**Not done.** The verifier's second sampler was not run; disclosed here rather than claimed. QMBL re-measurement decides.

## AI involvement

AI systems built, fitted and measured the state, and wrote this text. The refit and this update were done by Muse. A person approved the update.

Code and weights: https://github.com/jjoshua2/open-problems/tree/2fb0bc6c7497c6a77bbfe7b7bbf2ba8f47ee87fe/research/heg2d-ladder/claude-refits/refit-69p30
