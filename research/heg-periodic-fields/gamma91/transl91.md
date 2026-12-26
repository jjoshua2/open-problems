# Callable translation-invariant crystal for 91 electrons

Research only. Coordinates are Cartesian lengths divided by \(r_s=40\). Use float64. The primitive lattice rows are \(C\), and the supercell rows are \(L=UC\), with \(U=((9,1),(-1,10))\). The pinned polarized Gamma state \(f\) is defined in [crystal91.py](crystal91.py) and [jax91.py](jax91.py).

## Anchor and signed amplitude

Let \(b_1,b_2\) be the rows of \(2\pi C^{-T}\), \(b_3=b_1+b_2\), and \(\rho_j=N^{-1}\sum_a\exp(i b_j\cdot x_a)\). The combinations
\[
 z_i=\rho_i+1.5\,\rho_3\bar\rho_{3-i},\qquad i=1,2
\]
transform exactly as modes \(b_i\). Under a common translation \(t\), the anchor \(\theta=(\arg z)C/(2\pi)\) moves by \(t\) modulo the primitive lattice. The composite term uses the redundant third mode to reduce phase noise. Its coefficient is a heuristic. If either primitive mode vanishes, the other two can still fix the anchor. Define \(d_i=|z_i|^2-0.001^2\). When both are positive use
\[
 G=\exp[-\sum_i(0.012^2/d_i)^4].
\]
Otherwise set the amplitude to zero. The gate and all its derivatives vanish at the cutoff. The code guards both arguments of atan2 before evaluation. At gate zeros the sign is 0 and log magnitude is \(-\infty\). The gate imposes additional zeros and may increase the kinetic energy near weak order.

Write \(D t\) for displacement of every particle by \(t\). The signed trial is
\[
 \Phi(x)=G(x)\sum_j w_j f(x-D\theta(x)+D a_j).
\]
At an angular branch cut, a primitive translation permutes the determinant columns in cycles of odd length since each length divides 91. Gamma adds no wrap sign. Thus the signed amplitude is single-valued, invariant under arbitrary common translations and individual supercell wraps, and antisymmetric under particle permutations. This argument uses the fully polarized determinant on this particular cell. The anchor need not restore all point-group rotations. Near coalescence at fixed pair midpoint the anchor and gate are even in the relative displacement. Away from gate zeros and accidental cancellation of the leading odd term, division by separation leaves the same radial log slope \(r_s/3\). Cancellation of that term requires a higher partial-wave analysis.

Rule 0 takes one signed value at the anchor. Rule 1 uses the center and a hexagon of radius \(2\sigma\) aligned with the primitive lattice. A circular Gaussian of coordinate variance \(\sigma^2\) has degree-five cubature with center weight \(1/2\) and ring weights \(1/12\). Its second and fourth radial moments are \(2\sigma^2\) and \(8\sigma^4\). Undo the Gaussian by multiplying the outer weights by \(\exp(2)\) and normalize the sum. This approximates a flat integral for a nearly Gaussian summit with small polynomial corrections. The CLI defaults to \(\sigma=1/\sqrt{91p_0}\), expected for localized Gaussian orbitals with precision \(p_0\). Standalone project and native default to 0.068. Use the measured width explicitly when deploying a seven-point trial. Both rules enforce exact translation symmetry. Neither generally equals the Haar projection of \(f\).

## Local derivatives

Let \(J=\partial\theta/\partial x,\ y=x-D\theta+D a_j,\ A=I-DJ\). The code differentiates the complex Bragg sums explicitly. For one signed endpoint,
\[
 \nabla_x f=A^T\nabla_y f,\qquad
 \Delta_x f=\Delta_y f-2\langle J,(H_y f\,D)^T\rangle_F
 +\langle JJ^T,D^T H_y f\,D\rangle_F
 -\Delta\theta\cdot D^T\nabla_y f .
\]
The native code computes the two Hessian actions by centered differences at \(\pm 2\times10^{-5}\) of signed amplitude gradients relative to the midpoint value. It combines endpoints with signed weights before converting the trace to a log trace. The common Fourier log is translation invariant and added once at the original configuration. Check with JAX AD, the half-step difference, angular branches, gradient sum, wraps and cusp secants. A singular native endpoint cannot reliably supply its gradient from log derivatives and raises an exception.

For \(K=10^6/(2Nr_s^2)\), \(T_L=-K(\Delta\log|\Phi|+|\nabla\log|\Phi||^2)\) and \(B=T_L-K|\nabla\log|\Phi||^2\) in µHa/e. The center-of-mass gradient vanishes pointwise. Statistical kinetic balance tests sampling and derivatives together.

## Measuring the stencil from pinned draws

For a given relative shape write \(x=X+D u_0\) with \(X=x-D\theta(x)\). Translation invariance of the volume element gives normalized primitive Haar measure for \(u\) before weighting. Given this shape, a pinned draw has conditional density \(f(X+D u_0)^2/H(X)\), where \(H=\int f(X+D u)^2\,du\). Generate \(m\) independent auxiliary offsets from \(g\), a 97% wrapped Gaussian of width \(1/\sqrt{91p_0}\) plus 3% uniform. The image sum has a 10σ cutoff guard. Symmetrize over which of the \(m+1\) offsets came from the pin. Relative to \(\prod_j g(u_j)\), the joint shape and offset density is proportional to
\[
 R=\frac1{m+1}\sum_{j=0}^m \frac{f(X+D u_j)^2}{g(u_j)}.
\]
Consequently \(W=\Phi(X)^2/R\) estimates the normalization relative to the pinned one, and the energy estimate is \(\sum W E_L/\sum W\). The common Fourier log cancels. Extra offsets regularize small pinned amplitudes. They do not guarantee bounded ratios or good support. Inspect weight tails, auxiliary ESS, signed-stencil cancellations and gate zeros. Prefer fresh direct \(|\Phi|^2\) sampling for confirmation. The finite-sample ratio has ordinary ratio bias.

The optional [shift91.py](shift91.py) control independently integrates both endpoints with signed bounded weights on the same pinned draws. It targets the Haar projection in expectation. Paired differences against Haar and the pin use common chain deletes, lag and block checks, start parity and time splits. Widths, subsets and repeated shifts from the same bank are correlated screens.

## Replay

```bash
source gamma91/env.sh
research_cpu gamma91/transl91.py BANK --per 32 --test --haar --width .068
research_cpu gamma91/transl91.py BANK --rings 0 1 --haar
jax_cpu gamma91/test91.py --fit MODEL --bank work/day/BANK.npz --rings 0
jax_cpu gamma91/test91.py --fit MODEL --bank work/day/BANK.npz --rings 1
```

Run from the research root with built kernels, a sample91 bank and its fitted model. The native CLI writes gamma91/data/transl*.json. For a single point call transl91.project(x, cell, pinned, xp, rings, width), where pinned returns (sign,logabs) and xp is numpy or jax.numpy. The callable returns the same pair. Divide bohr coordinates by 40 before calling. For a native batch use transl91.native(s, x, mode, rings, width). Column 3 is the absolute signed sum divided by the unsigned sum. Native reweight returns [weight, E, T, balance, CM, cancellation, auxiliary ESS, zero indicator].

Default reweighting costs one full and four gradient calls per endpoint plus five gradient calls for the denominator and one common Fourier call per draw. The seven-point version is substantially more expensive. --haar adds two full endpoint calls and one midpoint call per draw. Output includes measured seconds and peak KiB.
