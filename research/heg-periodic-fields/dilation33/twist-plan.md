# Where does the boundary response come from?

[Reservation](https://github.com/jjoshua2/open-problems/blob/research-index/claims/X-heg-twist33.md) for a follow-up to the [33 measurements](https://github.com/jjoshua2/open-problems/blob/19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4/research/heg-periodic-fields/dilation33/README.md). Hold the 33 Local models, order and projection fixed. Use the final boundary twists. All contrasts here are **11 minus 10** in µHa/e. The original raw 128 fluid-minus-crystal contrast changed by +.824 ± .329 between twists. Estimate the crystal response on a common mixture. Keep the direct all-batch fluid contrast independent. No change to the mean-energy comparison or the original errors.

## Controls

For the triangular lattice let the unit vectors be the rows of B, cell $L=MB$. The matrix $S$ of a lattice symmetry gives $BR=SB$. A cell-preserving symmetry has integral $U=MSM^{-1}$, mapping translations by rows of L to rows of $UL$. The boundary phases of a function in sector q evaluated at rotated positions correspond to twist $Uq\bmod 2$ in the unrotated cell. Enumerate the 12 operations exactly. Check the occupied free shell as well. On the 64 torus the 60 degree rotation takes row 1 to row 2 and row 2 to their difference. Consequently $U(1,1)^T=(1,0)^T$. Test both fitted states at 12 held coordinates and a common shift. Check relative signs, log magnitudes up to one constant, gradients, kinetic energies and potentials. Any broken symmetry in the chosen determinant, cutoff or learned amplitude matters.

For the polarized free state, in scaled momenta with area $A=\pi N$, compute the kinetic sum and the exchange contribution

$$T_0={10^6\over 2Nr_s^2}\sum_{i\ \mathrm{occ}} k_i^2,\qquad X_0=-{10^6\pi\over NAr_s}\sum_{i\ne j\ \mathrm{occ}}{1\over|k_i-k_j|}.$$

Check exchange independently by counting translated occupied pairs. Only the difference on a fixed torus is meaningful here. The self term cancels.

## Measurement

Use the existing signed [two-sided comparison](../motion/bridge.md), including the guide in the midpoint and both endpoint densities as in [the density test](dilate.py). Boundary conditions differ. Only products **within** each twist are used. A mixed kinetic commutator can pick up boundary terms here. Discard no sign-changing rows. Generate all shift draws first, then take indices 0, 2, …, 4094 of each chain. Evaluate both local energies and guide densities on the resulting shared midpoint and displacement. Recover every original retained conditional weight, E, T and balance on its own twist. Check invariance under swapping the labels, agreement of potential energies and direct subset shifts. Repeat normalization after each chain deletion, preserve the source split and measure the largest paired influence on either side. For any single point contributing over 10% of squared influence, check signed kinetic traces at both endpoints of both states by separate stencils.

Each of Local 0 and 1 is an independent guided measurement. Require a consistent result. Compare the equal-repetition mean to .03 µHa/e and three chain and maximum block errors, or check if its three-error interval fits within ±.10. Keep the earlier raw means and time/start warnings. Absolute energy errors do not shrink merely because two twists are similar. No inference of stiffness from a single pair of twists.
