# Local scalar energies after allowing the Flex nodes to move

Flex retains 882 Fourier coefficients. Each three-density term in [the mesh](../day/densities.py) fixes one of its wavevectors to a shortest reciprocal lattice vector of the trial crystal. Many local correlations are possible without that choice. Here the same compact real-space construction is available in either trial. The **change** leaves every spatial zero of its own Flex parent in place.

## Two radial windows and an extra radial curvature channel

Use scaled coordinates, lattice spacing $a^2=2\pi/\sqrt 3$, $u=|\mathbf x_j-\mathbf x_i|^2/a^2$ and polar angle $\theta_{ij}$. For $p=0,1,2$ and $m=0,\ldots,6$ put

$$
f_p(u)=u^2[(4-u)_+/3]^3e^{1-u}(u-1)^p,\qquad
A_{mp}(i)=\sum_{j\ne i} f_p(u)e^{im\theta_{ij}}-
1_{m=0}\,(1-1/N)a^2\int_0^4 f_p(v)\,dv .
$$

The subtraction is the **uniform independent** background on area $N\pi$, with one central label excluded. The support fits strictly inside the centered torus parallelogram. All angular backgrounds with $m>0$ vanish by the disk integral. This normalization uses $r_s$ as length unit for both sizes. No electron labels distinguish spin groups.

The 151 extensive features sum over centers. The first three are $A_{0p}$. Then take all 42 $\operatorname{Re}(A_{mp}\overline A_{mq})$ with $p\le q$. Finish with 106 $\operatorname{Re}(A_{mp} A_{nq}\overline A_{m+n,r})$ for $0\le m\le n$, $m+n\le6$, $p,q,r\in\{0,1\}$. For $m=0$ require $q\le r$ and for $m=n$ require $p\le q$ to remove equivalent real products. Neighbor labels may repeat. A higher polynomial order does not isolate a pure particle count. The mixed products respond to relative angular alignment as well as local coordination. They are scalar under rotations and reflections and invariant under translations, wraps and permutations. They do not select a global bond axis. Even a large energy saving here cannot diagnose hexatic order.

The $u^2$ factor makes contact values and the first two derivatives of all directions vanish. The cubic cutoff does the same at the range boundary. For one relative vector the radial derivative is $(2r/a^2)f'_p(u)$, the angular derivative multiplies by $im$ and the Laplacian replaces $f_p$ by
$$
4(uf_p''+f_p')/a^2-m^2 f_p/r^2 .
$$
Both endpoints contribute to the total Laplacian. In the product rule include the central derivative, the negative sum of the neighbor derivatives. Without that term a trace silently loses cross-neighbor contractions. [The native kernel](angular.cpp) computes values, weighted gradients or full traces. [The controls](check.py) use explicit image sums, signed quadrature on a torus, geometric symmetries and finite differences.

## Fitting and energy identity

Let O be the feature vector and $K=10^6/(2Nr_s^2)$ in µHa/e. For each phase and each of the three nested feature sets train a separate step. Average each normalized moment over jobs, keeping twists equal. Use [bounded signed translation](../grid/bounded.md) for the crystal. Estimate
$$
G=K\langle \nabla O\,\nabla O^\mathsf{T}\rangle,\qquad
f_i=\operatorname{Cov}_{A_i}(O,E_L).
$$
Use 16 evenly spaced points in every A0–2 chain for G and every A3 and A4 point for the two independent forces. Use the same metric with absolute weights for the positive diagonal D. With $M=D^{-1/2}GD^{-1/2}$, set $\lambda=.03+\max(0,-\lambda_{\min}(M))$, $R=(G+\lambda D)^{-1}$. Compute $d=-R(f_3+f_4)/2$ and the signal proxy $b=f_3^\mathsf{T}R f_4$. Independent noise has zero expectation in the cross term for unbiased forces and a fixed independent metric. Normalized signed ratios have finite-sample bias. This extends the earlier [density step](../motion/refit.md).

Use $\alpha=\min(1,b/(d^\mathsf{T}Gd),.08/\sigma)$ where $\sigma$ is the largest training metric-job standard deviation of $O^\mathsf{T}d$ under signed and absolute weightings. Set $\alpha=0$ if the price or b is nonpositive. The off-diagonal quadratic prediction $2\alpha b-\alpha^2 d^\mathsf{T}Gd$ omits energy-dependent curvature, the cap and parameter uncertainty. Define $v=\alpha d$, $c=v^\mathsf{T}\langle O\rangle_{A3,A4}$, $J=.45\tanh((v^\mathsf{T}O-c)/.45)$. Transfer uses exactly v with c scaled by $N/128$, including on the separate Refit128 arm. Because this cap acts on the sum, the family is a finite-cell ansatz and need not be size extensive.

With $w$ the parent sampling weight, periodic integration by parts gives the exact variational expectation for the multiplier $\exp J$ in either state
$$
E'=\frac{\langle w e^{2J}(E_L+K|\nabla J|^2)\rangle}{\langle w e^{2J}\rangle}.
$$
The crystal uses the average endpoint local energy. The factor is the same at every global translation, so it commutes with projection. The additional squared-amplitude ratio lies between $e^{-.9}$ and $e^{.9}$ everywhere. The original projection weights can still cancel. Use signed ratio jackknives, preserving covariance between all trial energies on the same draws. A conventional **local** evaluation instead changes $E_L$ by $-K(\Delta J+2\nabla J\cdot\nabla\log|\psi|+|\nabla J|^2)$ before averaging. [Dressed](angular.py) implements this through the parent kinetic interface. A sampled reweighted gain is conditional on the sampled parent distribution and is distinct from a direct run. Report parent kinetic diagnostics separately.
