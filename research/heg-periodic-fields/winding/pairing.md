# What the total-spin projector does to kinetic energy

[Energy tests](README.md) · [Exact quadrature](../spinsector/projection.md) · [Independent enumeration](matching.py) · [One-axis estimate](axis.py)

Use $N=2m$ spinors $s_i=(\cos(\theta_i/2),\sin(\theta_i/2))$, $B=P_0\bigotimes_i s_i$, $W=\|B\|^2$, $T=\sum_\alpha\|\partial_\alpha B\|^2$, and $J_i=\nabla_X\theta_i$. Here $T$ is the spin derivative numerator before division by $W$ and multiplication by $K=5\cdot10^5/(Nr_s^2)$.

## A positive pairing sum

Let $M$ range over all perfect matchings. Write $|M\rangle$ for the product of normalized two-spin singlets, with endpoints in label order. The sum of $|M\rangle\langle M|$ commutes with permutations and has support in total spin zero. By the spin-half Schur–Weyl decomposition that space is the irreducible permutation representation of shape $(m,m)$. Its dimension is $\binom{2m}m-\binom{2m}{m-1}$. Taking traces of the sum over $(2m)!/(2^m m!)$ matchings gives $P_0=2^m\sum_M|M\rangle\langle M|/(m+1)!$. Contract with the spin product and its spatial derivatives. For $f_M=\prod_{ij\in M}\sin((\theta_j-\theta_i)/2)$,

$$
 W=\frac{\sum_M f_M^2}{(m+1)!},\qquad
 T=\frac{\sum_M\|\nabla f_M\|^2}{(m+1)!}.
$$

For generic angles $T/W$ is the mean of $\|\sum_{ij\in M}\cot((\theta_j-\theta_i)/2)(J_j-J_i)\|^2/4$ under probabilities proportional to $f_M^2$. At zeros differentiate the product directly. A matching with exactly one vanishing factor can contribute to $T$ even though it contributes nothing to $W$. [Checks against the SU(2) integral](data/matching.json) covered random, balanced, perturbed and three-angle cases at 4, 6, 8 and 10 spins. Largest absolute discrepancy was $6.7\,10^{-15}$ or less. The large runs use angular integration. Enumeration grows too quickly.

**At balanced collinearity the whole first derivative vanishes.** Rotate to $m$ angles 0 and $m$ angles $\pi$. Each of the $m!$ all-opposite matchings has squared amplitude 1 and derivative zero. Every other matching has at least two equal-spin edges and derivative zero too. Thus $W=1/(m+1)$ and $T=0$ for every Jacobian. This result concerns the spin cost at a configuration. Fluctuations, defects and spatial nodes still cost energy.

## A controlled limiting case

For $N$ divisible by four, take equal counts of $\delta,\pi+\delta,-\delta,\pi-\delta$. Write the SU(2) quaternion as $(a,b,c,d)$ with single-spin overlap $a+i(b\sin\theta+d\cos\theta)$. The product is

$$[(a^2+d^2\cos^2\delta+b^2\sin^2\delta)^2-4b^2d^2\sin^2\delta\cos^2\delta]^{N/4}.$$

Under Haar measure $t=a^2+d^2$ is uniform and $(a,d)=\sqrt t(\cos\phi,\sin\phi)$. At fixed $\kappa=N\sin^2\delta/4$ and increasing $N$, $t=1-O(1/N)$ dominates. Relative to $t^{N/2}$ the remaining weight tends to $\exp(-2\kappa\sin^2\phi)$. One differentiated spin on each side replaces its overlap $A_i$ by $A_i^*/4$, so the normalized diagonal trace has limiting integrand $\cos 2\phi$. This gives

$$
 (m+1)W\to e^{-\kappa} I_0(\kappa),\qquad
 \frac{4\sum_i\|\partial_{\theta_i} B\|^2}{N W}\to\frac{I_1(\kappa)}{I_0(\kappa)}.
$$

[Exact quadrature](data/collinear.json) over six values from 0 through 4 gave maximum trace errors .0766, .0434, .0226, .0115 and .00581 for $N=32,64,128,256,512$. Substituting the empirical second harmonic for the symmetric pattern fails quantitatively on BCC. Mean absolute error was .1355. Uneven site angles matter.

## A cheaper training objective

Choose $\alpha=\arg\sum_i e^{2i\theta_i}/2$. Freeze that axis at each configuration. Remove the common rotation by subtracting the row mean from $J$, then form $D=JJ^T$. Take $N+1$ equispaced angles $\phi$ modulo $\pi$ with a small origin shift to avoid zeros. Define

$$
 z_i=\cos\phi+i\sin\phi\cos(\theta_i-\alpha),\quad
 v_i=\sin\phi\sin(\theta_i-\alpha)/z_i,\quad w=\prod_i z_i.
$$

Retaining rotations about this axis gives a surrogate for the exact ratio,

$$
 \widehat{T/W}=\frac{\Re\sum_\phi w[\sum_i(z_i^*/z_i+v_i^2)D_{ii}-v^TDv]}{4\Re\sum_\phi w}.
$$

The product after cancellation is a trigonometric polynomial, so this grid integrates the single-axis expression exactly. Freezing the axis and omitting the rest of SU(2) are approximations. At 128 this uses 129 angular points versus 2,145 for the polynomial-exact sphere rule, or 192 for the existing approximate low-wavevector rule. No wall-clock speedup is assumed.

[Per-configuration tests](data/axis.json) use mean absolute error divided by the mean exact ratio, on pinned banks with 120–128 configurations. The comparison is to $\|J_{\rm original}\|^2/4$ before spin projection.

| Frozen high-wavevector pattern | Bare trace | Axis estimate |
|---|---:|---:|
| 54 BCC | 52.17% | 2.48% |
| 128 stripe, parent 10 | 8.32% | .70% |
| 128 stripe, parent 11 | 8.44% | .70% |
| 108 three colors | 3.88% | .61% |

These are exploratory checks on the same families used for development. None of the energy comparisons use this approximation. For training, try it before spending full quadrature on a candidate. Use the full norm and derivative for the final estimate.
