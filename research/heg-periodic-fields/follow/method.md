# Density products on a projected Slater state

Use [the spin and momentum projection and units here](../release/method.md). The input is in units of $r_s$ bohr. For BCC54 multiply the [two-step state](../release/data/fits1.json) by $e^{u(X)}$ with $u=\theta^T F$. Define $\rho_a=\sum_j e^{i q_a X_j}$ with $q_a=2\pi a/L$ and $0<|a|^2\le30$. Build the following real scalar sums.

* 33 stars of $\rho_a\rho_{-a}$ with one member per inversion pair.
* 61 orbits of $\operatorname{Re}\rho_a\rho_b\rho_c$ with $a+b+c=0$. The distinguished leg $c$ is from a half-star of (330), a BCC Bragg vector. Remove duplicates under interchange of a and b, group simultaneous signed permutations of axes and retain repeated particle indices. This couples two density modes through a fluctuating crystal amplitude without selecting a crystal origin.

All terms are symmetric and commute with translations and spin projection. A positive scalar preserves the zeros of the already node-released trial. The smooth permutation symmetry gives no linear relative radial slope at coincidence. The first derivative of each density contributes $i q_a e^{i q_a X_j}$ on particle j. For a product indexed by a list of legs A, including repeated legs,

$$
\Delta\prod_{\ell\in A}\rho_\ell
= -\left(\sum_{\ell\in A}q_\ell^2\right)\prod_{\ell\in A}\rho_\ell
-2\sum_{\ell<m}q_\ell\cdot q_m\,\rho_{\ell+m}\prod_{k\ne\ell,m}\rho_k .
$$

Here leg sums refer to wavevectors and $\rho_0=N$. [Native evaluation](fields.cpp) uses powers of three fundamental phases and collects sensitivities by leg before contracting gradients. [Python](common.py) fixes the mode ordering and the labelled orbit table. The compiled phase table is specific to the cubic 54-electron cell and indices from −5 to 5.

## Optimization and independent tests

For $K=5\times10^5/(Nr_s^2)$ in µHa/e, the kinetic shift of each endpoint is $-K(\Delta u+2\nabla u\cdot\nabla\log|\Psi|+|\nabla u|^2)$. In a periodic integral weighted by the product of endpoints, integrate the divergence of $e^{2u}\Psi_+\Psi_-\nabla u$ to zero. The linear derivative terms in the endpoint average then contribute twice the positive square. The exact common-amplitude ratio is

$$
E[u]=\frac{\langle w e^{2u}(E_{\rm end}+K|\nabla u|^2)\rangle}{\langle w e^{2u}\rangle}.
$$

Here $w$ is the signed translation importance weight. This works because the scalar and its derivatives are identical at the translated endpoints. It does not cover a change of nodes. The reported reweighting ESS fraction uses $e^{2u}$ alone. Direct estimates use new samples and the unintegrated local kinetic energy. Diagnostics include the signed weight tails and the gradient cross-check.

[First fit](fit_charge.py) uses pinned $b=\mathrm{cov}(F,E_L)$ and $G=K\langle\nabla F\nabla F^T\rangle$ on s2. Minimize the surrogate $2b^T\theta+\theta^T G\theta$ with relative diagonal ridge .04. Multiply by the smaller of .90 and $.40/\mathrm{sd}(u)$. This is a search metric, not the full Hessian. Score three choices on confirm and draw new chains for the selected one. The [second step](refine.py) uses chargeA, .08 ridge and limits .75 and .25. Test on chargeB and chargeC, then sample the new state directly. The two refits share the initial parent. Neither uses longA or longC for fitting.

## A prediction to test across cells

For an independent complex Gaussian density mode write $P(\rho)\propto\exp[-|\rho|^2/(NS)]$. A log amplitude $\lambda|\rho|^2$ changes the inverse width by $-2\lambda$. With the long-wave single-mode estimate $S_{\rm pl}=q_{\rm phys}^2/(2\omega)$, $\omega^2=4\pi n$ in 3D and $2\pi n q_{\rm phys}$ in 2D, inserting $q_{\rm phys}=q/r_s$ gives

$$
\lambda=\frac{S_{\rm parent}^{-1}-S_{\rm pl}^{-1}}{2N},\qquad
S_{\rm pl}=\frac{q^2}{2\sqrt{3r_s}}\ (3D),\qquad
S_{\rm pl}=\frac{q^2}{2\sqrt{2r_s |q|}}\ (2D).
$$

Use a single member of each inversion pair in the smallest shell. [Calibration](plasmon.py) uses only the pinned structure factor for this predictor and separately estimates the local energy tangent. [Held-out tests](waves.py) report the reweighted pinned width and projected energy. The equation predicts a change given a measured starting width. It assumes a Gaussian mode and a long-wave dispersion at finite q. Agreement of the width alone is insufficient to predict energy.

## Assignment-based color proposals

[Stripe](assign.py) solves one bipartite linear assignment of the 128 coordinates to the 128 sites with squared lengths after wrapping fractional coordinates into the centered parallelogram. These representatives suffice for a proposal on the skew torus. The resulting A/B groups depend only on the coordinates up to zero-probability ties. Select $k'$ uniformly on 0 through 64 and uniform exchanged subsets in both groups. Within-spin row permutations are quotiented out. The log Hastings correction remains $2\log[\binom{64}{k'}/\binom{64}k]$. Rejection and acceptance always use the full projected spin amplitude at the pinned origin. Tighter and wider starts alternate. Every fifth iteration attempts a full recoloring, with joint Langevin moves and occasional opposite-spin swaps on other iterations.

[Tests](hungarian.py) check row permutations, cell wraps, reversal of the proposal ratio and an explicit 70-state transition matrix. For comparison both algorithms are scored using the old cosine definition of k and the same pinned $M^2=|\sum_i \sigma_i e^{iq_M X_i}/N|^2$, with $\sigma_i=\pm1$. Per-bank histograms inside the direct energy files use the sampler's own k. The physical [order estimates](ordering.py) separately include signed translation weights.
