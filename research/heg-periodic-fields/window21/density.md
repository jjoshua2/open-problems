# Additional test at the same square point

Frozen before these refits. The angular fit on the frozen 21/30 rounds parent predicts only about 0.12 µHa/e on its training split. Test whether the remaining error is in correlations tied to the finite cell, in short-range correlations, or in insufficient training. Keep the angular held-out tests independent.

For the square, write $L^2=\pi N$ in $r_s$ units. The triangular spacing satisfies $a^2=2\pi/\sqrt3$. The first Bragg radius $4\pi/(\sqrt3a)$ corresponds to squared shell index $2N/\sqrt3=24.25$. For the polarized free gas, $k_F=2$ in these units and $2k_F$ corresponds to $4N/\pi=26.74$. Neither identity predicts an energy benefit. Choose four complete square shells 17, 20, 25, 26 along the rising edge and around these scales. Include both inequivalent kinds of squared length 25. Omit the redundant negative of each reciprocal vector. None of these shells is in the existing four long-wave terms.

For each round $r$ let $A_k=N^{-1}\sum_i\exp(ik\cdot z_i)$ and $Q_s=\operatorname{mean}_{k\in s}|A_k|^2$ for each shell. Add
$$U_r=N\sum_{s,p=1,2,3} f_{rsp} Q_s^p,$$
$$\delta z_{ri}=-\sum_s\sum_{p=0}^2 m_{rsp} Q_s^p\operatorname{mean}_{k\in s}
 \frac{2k}{|k|^2}\operatorname{Im}[e^{ik\cdot z_i}A_k^*].$$
The displacement in brackets with the minus sign is $N\nabla_i Q_s/|k|^2$ on the shell. Include $U$ on the final coordinates too. The 84 new coefficients retain the polarized plane-wave orbitals and all translations. They can move spatial nodes. This uses the existing rounds order function with a new choice of vectors. No crystal ramp, fixed site positions or symmetry breaking field. Test zero-extension parity and nonzero derivatives.

Use independent Newton trajectories for the refit control, the density version and a separate closer-neighbour fit restoring the two missing splines. Optionally try the combination and another round. Start with 60 iterations on 2048 walkers per arm, 15% short-time curvature and the same short displacement constraints. The refits share starting walkers from the earlier training split. Preserve both the frozen parent and equal-step refit. Compare the new states on new trajectories, with a two-sided bridge for different nodes. Report time too. Confirm only a frozen selection with fresh seeds. Test high density and compression before launch of a full research pair.
