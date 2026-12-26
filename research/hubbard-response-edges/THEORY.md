# A bounded step with a one-hop energy comparison

Consider a finite real symmetric Hamiltonian and a normalized real parent $\psi$. All energies in the derivation are **total** energies. Let $p_x=\psi_x^2$ and $u_x=(H\psi)_x/\psi_x$ on its support. Write $E=\mathbb E_p u$. At a zero of the parent, assign any bounded value to the filter. Its amplitude stays zero.

Choose a fixed real center $b$ and $\tau>0$. Set

$$
g_x=\tanh((u_x-b)/\tau), \quad f_x=1-a g_x,\quad \phi_x=f_x\psi_x .
$$

For $0<a<1$ the signs and zeros are unchanged. This cannot repair the missing spin sector in the [3×3 example](../hubbard-shell-sectors/PROOF.md). On a node of one component in a sum, first form the total amplitude and Hamiltonian action. Apply the filter to the full state.

## A sufficient step, independent of the center

Let $\mu=\mathbb E_p g$, $V=\mathrm{Var}_p g$, $C=\mathrm{Cov}_p(u,g)$, and $W$ be any upper bound on the spectral width in the fixed-particle sector. For independent draws $x,y$ from $p$,

$$
2C=\mathbb E[(u_x-u_y)(g_x-g_y)]\ge\tau\mathbb E[(g_x-g_y)^2]=2\tau V.
$$

The inequality follows from monotonicity and Lipschitz constant $1/\tau$. Write $r=(g-\mu)\psi$. Then $\langle\psi,r\rangle=0$, $\|r\|^2=V$, and $\langle\psi,(H-E)r\rangle=C$. Expanding $\phi=(1-a\mu)\psi-ar$ gives

$$
\|\phi\|^2(E_\phi-E)
=-2a(1-a\mu)C+a^2\langle r,(H-E)r\rangle
\le [-2a(1-a)\tau +a^2W]V.
$$

Thus every $0<a<2\tau/(W+2\tau)$ lowers the energy if $V>0$. If $V=0$ the state is proportional to the parent. A constant local energy on the support alone need not certify an eigenstate when there are zeros. Any bounded increasing filter in $[-1,1]$ with the same Lipschitz bound obeys this argument. The proof concerns the exact mathematical state. It uses no Monte Carlo estimates.

At positive $U$ for $n$ particles per spin, let $\epsilon$ denote the ordered one-particle kinetic eigenvalues. One width bound is

$$
W=2\left(\sum_{\rm highest\ n}\epsilon_i-\sum_{\rm lowest\ n}\epsilon_i\right)+Un .
$$

The kinetic term is the range of the two spin fillings and $0\le D\le n$. With $\tau=1.5$, $a=\tau/(W+\tau)$ is about 0.002323 on 6×16 and 0.001162 on 6×32. The conservative implementation uses the looser $12N$ bound, with $N=2n$, from a four-neighbor hopping band of width eight and $U=8$. **Neither 0.06 nor 0.12 is covered by this sufficient condition.** Those gains need measurement.

## Evaluate an arbitrary real diagonal step using one random edge

For any fixed real multiplier $f$, expand the square and use $H_{xy}=H_{yx}$ to get

$$
\langle f\psi,H f\psi\rangle =
\sum_x p_x u_x f_x^2
-\tfrac12\sum_{xy}H_{xy}\psi_x\psi_y(f_y-f_x)^2 .
$$

Sample $x$ from $p$, then $y$ uniformly among its $d_x$ nonzero off-diagonal connections. The second term has the unbiased estimator

$$
J(x,y)=-d_x H_{xy}\frac{\psi_x\psi_y}{p_x+p_y}(f_y-f_x)^2 .
$$

Set $J=0$ for an isolated site in configuration space. For an unordered edge the two orientations contribute probabilities $p_x/d_x$ and $p_y/d_y$. The degrees cancel, and the sum of their weights cancels the denominator. The overlap factor has magnitude at most $1/2$, even near a node. Use the fermionic hopping sign in $H_{xy}$. A plain amplitude ratio without that sign fails. When $H$ has many neighbors, a different proposal with full support can replace $d_x$ by its inverse probability.

With $w$ denoting the sampling weight, estimate $E_\phi$ as the sum of $w(u f^2+J)$ divided by the sum of $w f^2$. In the code, $H_{xy}=-s$ for fermionic reordering sign $s$, and both $J$ and $u$ are divided by the site count. One uniform draw per block of two or three consecutive parents, multiplied by the block size, keeps the numerator unbiased in stationarity. The ratio has finite-sample bias. Replacing $J$ by $|J|$ gives an upper bound **in expectation for the numerator**, useful as a sensitivity test. A finite Monte Carlo estimate of that quantity is still uncertain.

For $f=1-ag$, the entire energy change for all $a$ can be evaluated from the same samples using the covariance $C$, the second moments, and the edge cost for $g$. For a linear combination of many features the edge part of the small Ritz matrix is a weighted outer product of feature differences. The [inexpensive model](cheap.py) uses absolute edge and diagonal penalties for a regularized fit. This fit did not transfer.

## Eight stripe translations

Write $v_j=s_j\psi(T_j x)$ with the reordering sign of both spins, $h_j=v_j u(T_jx)$ and $D=\sum_j v_j^2$. Here $\psi$ is a **single** stripe. The eight shifts close on the state, including the phase. On a translation-invariant statistic one may replace samples from the single stripe by those from the uniform orbit mixture. This is an averaging identity, independent of whether different shifts overlap. For the zero-momentum sum use

$$
w=\frac{(\sum_j v_j)^2}{D}\le8,\qquad u_0=\frac{\sum_j h_j}{\sum_j v_j}.
$$

The single-stripe comparator on the same orbit is $\sum_j v_j h_j/D$. At other momenta use the real part of the conjugate Fourier amplitude times the Fourier action and divide sums by the corresponding norm sums. Parseval recovers the single-copy estimates. In the filtered 6×16 test the hop is uniform in the current configuration and its conditional expectation is translation invariant. For 6×32 the correction instead uses directly sampled single-copy configurations with weight one.

## Exact numerical controls and limits

[exact_edges.py](exact_edges.py) enumerates both orientations of every edge on two parents for each of the 165 graph, filling and interaction choices in the earlier study. It uses a Gutzwiller-weighted determinant and its two-step Ritz vector. It compares the expected edge numerator with a direct sparse quadratic form and checks the width inequality. The center in these controls is the actual parent energy. The table's `safe` column is the **energy change** at $\tau/(W+\tau)$. Energies and changes are per site. $C$, $W$ and the smoothing scale use total-energy units.

The largest discrepancy across the three steps and 330 states was below $5.4\times 10^{-15}$ per site. Both empirical steps lowered 327 states by more than $10^{-12}$ per site. The other three were the 3×3 PO, 3+3 determinant at all three couplings, with effectively zero filter variance. The two-step Ritz vectors on those cases could improve. The exact-state tests check the algebra on these finite problems. They give no general guarantee for the empirical steps.

The approach estimates a comparison cheaply when local energies are available. It does **not** give the scorer a cheaper exact amplitude for the corrected state. The calculation also does not certify a ground-state energy or a new leaderboard value.
