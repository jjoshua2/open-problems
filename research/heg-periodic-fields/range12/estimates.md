# Signed kinetic diagnostics and controlled range tests

Use $K=500000/(Nr_s^2)$ in µHa/e and coordinates in units of $r_s$. Denote the projected local energy of the two-range state by E and that of the Wide state by $E_W$. At fixed global translation offset, average the two local kinetic energies at left and right endpoints and add the invariant potential. Use equal endpoints for the fluid. All the local corrections here are translation invariant and are applied to the same parent nodes.

## Three weak kinetic tests

For log increment U between Wide and the two-range state, define $P=K|\nabla U|^2$, $R=E-E_W-P$. If $\rho=\psi_L\psi_R$ denotes the **signed** product of the two corrected amplitudes, the ordinary derivative gives

$$
\rho R=-K\,{\rm div}(\rho\nabla U).
$$

Differentiating both endpoint factors accounts for the second copy of the gradient price. Integrating over the periodic cell against any smooth h gives $\langle h(U)R-h'(U)P\rangle=0$. Test $h=1,U,\exp(-2U)$ separately. The third reverses the amplitude change. In the first two, $R$ has only simple score poles at regular zeros. The direct kinetic residual $B=T-K\nabla\log|\psi_L|\cdot\nabla\log|\psi_R|$ has a double pole at coincident endpoint nodes. In particular the direct fluid's raw B variance can diverge. Direct sampling errors on that quantity are descriptive.

## Integrate over the proposal origin first

For fixed midpoint and displacement let b run over midpoint, left, right. Let $D_b$ denote the unnormalized sampling masses, including the mixture probabilities, the wrapped Gaussian for the midpoint proposal and the squared amplitude at b. The direct conditional weight is $W_0=\rho/\sum_b D_b$. The guided pinned law multiplies the squared state by $F_b=1+|\nabla\log|\psi_{\rm Refit,b}||^2/(3N)$. Compute F before either angular increment. The relative factor after eliminating the sampling origin is

$$
a=\frac{\sum_b D_b F_b}{\sum_b D_b},\qquad W_g=W_0/a.
$$

In a guide draw, $W_0/F_{b_{\rm sampled}}$ has the same conditional mean. [Replay](inspect12.py) reconstructs the displacement using its separate stream, checks F and the conditional weights, and compares the two estimates with paired errors. In the fluid use $W_0=1$ and $a=F$. The pinned high-gradient event uses its own likelihood correction at the sampled point.

With equal mass per direct and guided bank let brackets denote the empirical mixture of the two origin-marginalized laws. The physical estimate is a signed ratio. Fit the relative normalization Z using the positive proposal law, before signed weighting.

$$
u=\frac{Z}{Z+a},\quad \langle u\rangle=\tfrac12,\quad
\hat A=\frac{\langle uW_0A\rangle}{\langle uW_0\rangle}.
$$

This follows because the guided law is the direct law times $a/Z$. In the Wide contrast include the extra $\exp(-2U)$ in both integrals for Wide only. The influence of one point for a physical ratio, up to source centering, is

$$
 I=I_0-\frac{u-1/2}{\langle u(1-u)\rangle}\langle (1-u)I_0\rangle,
 \qquad I_0=\frac{uW_0(A-\hat A)}{\langle uW_0\rangle}.
$$

Use the influence for lag and block errors, and refit the root in each chain deletion with fixed source masses. [Code](mixture.py) tests a discrete example with negative weights, known means and a numerical derivative of all outputs. Nothing forces B or the weak moments to vanish. This reuses the primary draws as a sensitivity test.

## Matched fields

The radial variable is squared separation divided by squared range, in units of the triangular spacing. [Coupled moments](coupled.py) use the [earlier smooth fields](../flex24/angular.md) with both relative lengths 1 and .72. Scale the uniform background by squared length. Same and Short each include exactly the [previous 597 monomials](../flex24/wide.md). Joint solves their union with both blocks of the signed kinetic metric, including the cross block. Mixed adds all conjugacy-unique real products with total angular index zero, both ranges present and degrees 2 through 4. For pairs include all radial indices 0 to 2. For degree 3 limit the total radial degree to 1 and for degree 4 use only the leading radial channel.

The [native kernel](two.cpp) takes both orientations of each periodic edge. It accumulates derivatives of the center as the negative sum over neighbors and takes the trace including products between the two ranges on a common edge. Keep the same single cap .45 on the entire new exponent, and the original normalized damping, cross-signal and trust rule. Every new candidate V is measured from the true Wide local energy. On Inner trajectories use

$$
 E[V]=\frac{\langle W\exp[2(V-U)](E_W+K|\nabla V|^2)\rangle}
               {\langle W\exp[2(V-U)]\rangle}.
$$

Here W includes the actual sampling-law correction. Wide observations use $U=0$. As the two extremes share zeros and $|U|,|V|\le .45$, the new squared ratio is bounded by $\exp(1.8)$ and its reciprocal. Signed projection still needs cancellation checks. Correlated differences, including the difference between scales, use common chain deletions.
