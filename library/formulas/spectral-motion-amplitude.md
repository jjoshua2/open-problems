---
title: Bounded function of the displacement strain in the outer amplitude
origin: ours
source: 
models: HEG2D
status: derived
checked_how: Claude, 2026-12-23: gradient of the power series, the closed form, the bounds 5/4 and 185/144, the zero test and the Rayleigh bound all confirmed numerically on random symmetric matrices. Compared with state_response.py lines 40 to 47, compact.py, generate.py lines 15 to 43, candidate.py and response.py line 43.
code: spectral-capped-adapter, constrained-amplitude-solver, response-polynomials
experiments: V-052, E-052, E-053, E-164, F-054, F-059, V-055, E-072
added: 2026-12-23, Claude
---

$$
A=p\,P-\kappa\,D^Tf(H)D,\qquad H=\nabla D,\qquad
f(h)=\frac{(\alpha+\beta h)^2}{1+16h^2},\qquad 0\le f(h)\le\alpha^2+\frac{\beta^2}{16}.
$$

| Use | $p$ | $\alpha$ | $\beta$ | Upper bound of $f$ |
|---|---:|---:|---:|---:|
| 8 steps, plain states, $r_s$ about 30 | 5/3 | 1/2 | 4 | 5/4 |
| 16 steps, amplitude doubled, 26 electrons at $r_s=50$ | 3/2 | 2/3 | 11/3 | 185/144 |

**Symbols:** $D$ the displacement field in fractional units, $H$ its symmetric derivative, $P=-\tau V_\ell$ and $\kappa=L^2/(2\tau)$ as in [the time formula](imaginary-time-displacement-amplitude.md). $A$ adds to $\log|\Psi|$.

**Why this shape.** The plain powers $M_j=-\kappa D^TH^jD$ can turn positive without limit when $H$ has negative eigenvalues. That broke $2P+6M_1$ (F-054) and the higher powers (F-059). A squared numerator over $1+16h^2$ keeps the motion part between $-\kappa f_{\max}|D|^2$ and zero.

**Gradient of the powers**, for a field that is itself a gradient, with $T(u,v)$ the second derivative of $D$ contracted twice:

$$
\nabla M_j=-\kappa\Big(2H^{j+1}D+\sum_{i=0}^{j-1}T(H^iD,\,H^{j-1-i}D)\Big).
$$

**Linear coefficients.** With $R_j=-\kappa D^TH^j(1+16H^2)^{-1}D$ and $Q=-\kappa|D|^2$, the family is $A=pP+qQ+rR_0+sR_1$ and $f=q+(r+sh)/(1+16h^2)$. The first row is $(5/3,1,-3/4,4)$, the second $(3/2,121/144,-19/48,44/9)$. It is non-negative for all $h$ when the matrix with rows $(q+r,\,s/8)$ and $(s/8,\,q)$ is positive semidefinite.

**Holds when:** the first row was fitted on 21 electrons at $r_s=75$ and 37 at 40, both polarized, and rounded after seeing results at 30. The second was fitted on the capped 26-electron neural state. They depend on what the starting state already contains. Bounding this term does not prove that the full state is stable.

**A cheaper scalar** replaces the solve by $(v^Tv)^2/(v^TCv)$ with $v=(\tfrac12+4H)D$, $C=1+16H^2$. It never exceeds the exact value (E-164).

**In the code:** [the adapter](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/state_response.py#L33-L47), [features and gradients](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/generate.py#L15-L43), [second row](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-response/candidate.py#L1-L8).
