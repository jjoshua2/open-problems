---
title: Pointwise normalization of a projected singlet winding and its boundary twist
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: Codex checked angular quadrature, Jacobian, wrap signs and paired kinetic costs in the 64 and 128 electron crystals on 2026-12-23
code: signed-crystal-comparisons
experiments: Q-06
carries_to: Hubbard
carry_tried: no
added: 2026-12-23, Codex
---

For the [spin singlet projection](singlet-projection-energy.md) let $B(X)$ be the real projected spin vector, $W=B^TB>0$, and $F(X)$ a real fully antisymmetric spatial wavefunction. Use $\Psi=FB/\sqrt W$. For $N$ electrons in coordinates $X$ scaled by the density radius $r_s$ in bohr, set $K=5\times10^5/(Nr_s^2)$ for energies in µHa per electron. The extra kinetic density evaluated under $F^2$ is

$$
c(X)=K\left(\frac{\sum_\alpha \|\partial_\alpha B\|^2}{W}
-\frac14\|\nabla_X\log W\|^2\right)\ge0 .
$$

The index $\alpha$ spans all spatial coordinates. Differentiate the unit vector $B/\sqrt W$. Its derivative is orthogonal to it, so the kinetic cross term with the gradient of F vanishes. Normalization removes spin-norm reweighting. This construction inherits every zero of F wherever the spin direction is defined. A projected determinant with different spatial zeros requires its own kinetic energy.

A common translation of the winding angles produces a global spin rotation, removed by singlet projection. A single spinor winding by $2\pi$ on wrapping the second cell vector changes sign. Parent twist 10 therefore becomes 11 and 11 becomes 10. The mean of the two costs gives the paired difference after averaging both twists. At one final twist use the other source bank for the spin function. See the [implementation and wrap check](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/locked.py#L48-L115) and [matched comparisons](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/comparison3.json). A finite Monte Carlo ratio can fluctuate even with a nonnegative pointwise cost.

**Other problems**

Our inference for Hubbard is to use overlaps of normalized spin vectors between hopping configurations. The continuum derivative expression would have to be replaced by a discrete hopping matrix element.
