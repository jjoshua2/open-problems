# HEG2D/square_90_P_45_45_30: refitted size-transfer Slater-Jastrow-backflow state (Muse)

**Update.** This entry first gave -0.03184130 +- 0.00001596 Ha per electron. Direct sampling of that packaged state with the sampler below puts it at -31859.25 +- 1.41 microhartree per electron (7,680 samples, 64 chains). The entry now carries a refitted, lower state, prepared by Muse Spark at the account owner's direction.

**State.** A Slater-Jastrow-backflow state carried over from a 26-electron cell, with a fixed eight-step coordinate map, a softened Coulomb amplitude, Gaussian wavelength terms and a contact term. Now refitted at this size and density (45+45 electrons, rs = 30):

- the pair, charge-shell and spin-shell coefficients, the backflow coefficients, and the strengths of the amplitude terms, which were fixed numbers before (the displacement cost of the old layer is now zero);
- a three-electron term with 78 coefficients: products of bounded neighbor vectors, from Gaussians of six widths, for same and opposite spin. The exponent of each electron, w, enters as c tanh(w / c) with c = 0.5, so a crowd of electrons cannot collect weight.

The fit used the linear method over 2 rounds of 3,840 samples each, chosen on held-out chains (held-out gains -39.55 +- 2.75 and -3.83 +- 1.03 microhartree per electron); a third round on 7,680 samples predicted only -0.54 +- 0.49 more, so the round-2 coefficients are the entry.

## Measurement

Our own sampler, not the official verifier: -31905.0 +- 0.74 microhartree per electron, from two runs with new seeds (-31905.96 +- 1.01 and -31903.85 +- 1.10), 64 chains and 7,680 samples each. One run started from uniform random positions and one from a jittered grid. The runs came after the fit. Split R-hat is 1.002 or less, no stuck chains. The chain moves in the coordinates before the map and accepts with the exact weight, Jacobian included.

That is 45.7 +- 1.6 microhartree per electron below the packaged state measured the same way, and 167.7 below the listed variational value -31737.3 +- 0.2 (Azadi-Drummond-Vinko classic SJ variational). The projected SJ-DMC row -31919 +- 1 remains lower than this entrant; no claim is made against the projected row.

**Checks.** The C++ kernels agree with the packaged JAX entry to a log-psi spread of 2.0e-7, and the new entry form agrees with the kernels to 8.1e-7. The verifier's 20 compression maps, in our own code, all pass (0 failing) on 512 samples. In our own crowding test, 108 chains started with a tight cluster of 3 to 45 electrons in an otherwise ordinary configuration; after 6 rounds none had reached a weight above the ordinary range (0 above in every round), and 1 cluster remained together at far lower weight (log weight -3037 against an ordinary 327.7 +- 8.4). The two forms of the kinetic energy differ by 5.4 +- 11.5 and -16.9 +- 11.8 microhartree per electron in the two runs; with the gradient form's near-node tail summed from its power law (top 0.003), the difference over both runs is -13.0 +- 6.0. The entry form contains no asinh and no erf operation (erf/erfc are a Chebyshev fit), for verifier export.

**Not done.** No full verifier run and no local verifier light score (shared CPU host); disclosed - this is our own measurement and QMBL re-measurement decides.

## AI involvement

Prepared by Muse Spark (an AI system) at the account owner's direction: the refit, measurement, checks and this text. Not checked by a person.

Code and weights: https://github.com/jjoshua2/open-problems/tree/313fd49d77ee84fc714a419462157ac9b1ed1367/research/heg2d-ladder/claude-refits/refit-90b30
