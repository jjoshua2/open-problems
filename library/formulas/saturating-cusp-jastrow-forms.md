---
title: Saturating pair-Jastrow cusp forms (erf vs exponential vs polynomial cutoff)
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: exact derivatives and numeric tail moments / pair local energy, Muse 2026-12-23, O-29
code:
experiments: O-29, F-064, F-068
carries_to: Hubbard
carry_tried: no
added: 2026-12-23, Muse
---

$$
u_{\rm poly}=\frac{aL_c}{3}\left[1-(1-r/L_c)^3\right],\quad
u_{\rm exp}=a\ell(1-e^{-r/\ell}),\quad
u_{\rm erf}=a\ell\frac{\sqrt\pi}{2}\operatorname{erf}(r/\ell)
$$

**Symbols:** $u(r)$ pair log-Jastrow, $a=u'(0)$ exact cusp slope
($1/(d-1)$ singlet, $1/(d+1)$ triplet, physical units), $L_c$ polynomial
cutoff (cell scale), $\ell$ saturation length. All three have $u'(0)=a$;
$u'_{\rm poly}=a(1-r/L_c)^2$, $u'_{\rm exp}=ae^{-r/\ell}$,
$u'_{\rm erf}=ae^{-(r/\ell)^2}$.

**Holds when:** matched cusp slope; comparisons at matched saturation
$U_\infty$ or stated $\ell$. At matched $U_\infty$ the erf tail moment
$\int(U_\infty-u)r^{d-1}dr$ is 0.71x (2D) / 0.60x (3D) the polynomial's;
the exponential's is 2.2x / 4.4x worse. Short $\ell\sim r_s$ separates the
cusp carrier from long-range correlation but raises pair local-energy
variance unless RPA shells refit (O-29).

**In the code:** research/o29-saturating-cusp/cusp_forms.py on branch
muse-o29-saturating-cusp-20261223 at 83ea0c8.

**Other problems** (our inference, not tested): Hubbard doublon-holon
factors have no cusp; a saturating form there is just a range choice.

The exact contact slopes are on [pair-cusp-with-backflow](pair-cusp-with-backflow.md).
