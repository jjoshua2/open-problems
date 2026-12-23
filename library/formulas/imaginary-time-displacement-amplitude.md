---
title: Pair amplitude and displacement cost from one imaginary time
origin: ours
source: holzmann-2003, taddei-2015, militzer-2009, chin-2004
models: HEG2D
status: derived
checked_how: Claude, 2026-12-23: matched the free-particle exponent by hand and recomputed tau = 18.96989 from the stored coefficient. Compared with laws.py, export_laws.py and state_response.py. Checked the periodic Coulomb sum with three Ewald splittings. Reran replay_laws.py and replay_balance.py, both pass.
code: mapped-state-adapter, spectral-capped-adapter, response-polynomials
experiments: E-044, E-045, F-048, F-049, F-050, F-053, V-046, V-050
carries_to: HEG3D, Hubbard
carry_tried: no
added: 2026-12-23, Claude
---

An extra backflow layer moves every electron by $tD(x)$ and multiplies the wavefunction by $e^{A}$. One number, an effective imaginary time $\tau$, then sets both terms of $A$:

$$
A(x)=-t\left[\tau\,V_\ell(Lx)+\frac{L^2}{2\tau}\sum_i |D_i(x)|^2\right],
\qquad \tau=\frac{L^2}{2\kappa},
\qquad \Psi_{\rm new}(L\,T(x))=\Psi_0(Lx)\,e^{A(x)} .
$$

**Symbols:** $x$ positions in units of the box side $L$ (bohr). $D$ displacement field in the same units, $T$ the map made of $n$ steps of $hD$ with $t=nh$. $\tau$ in inverse hartree. $V_\ell$ total periodic Coulomb energy in hartree (not per electron), with the nearest image $1/r$ replaced by $\mathrm{erf}(r/\ell)/r$, $\ell=4\sqrt\tau$, all other images kept, and constants dropped. $\kappa$ is the older fitted coefficient in $\log|\Psi| \ni -t\kappa\sum_i|D_i|^2$, equal to $4096\times1.3140393646742752=5382.305$ for 26 electrons at $r_s=50$, which gives $\tau=18.96989$. $A$ adds to $\log|\Psi|$, not to $\log|\Psi|^2$.

**Where it comes from:** the free kernel for $H=-\tfrac12\Delta+V$ over time $s$ carries $-|R-R'|^2/(2s)$ in its exponent. Put $s=t\tau$ and $R-R'=tLD$: the exponent is $-tL^2|D|^2/(2\tau)$. The simplest split puts $-sV$ at one endpoint.

**Holds when:** it is a trial function, not a projection. It assumes one representative displacement stands in for the integral, a field that doesn't change along the path, and unequal treatment of the two endpoints. The softening width $4\sqrt\tau$ is a choice. Any width is allowed because the energy always uses the bare Coulomb interaction.

**How independent is the time?** [physics.md section 1.1](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md#L17-L34) calls a regression of the old pair term on the potential a second, independent route to $\tau$. The source note says the opposite: both terms came from one joint fit, so it is a consistency check. The stored values are 18.30 to 18.64 on the four archived runs (within 4%) but 17.69 to 18.40 on the four fresh ones (3 to 7% low).

**Two mistakes to avoid**
- The displacement cost is negative in $\log|\Psi|$. Published three-body terms often have the other sign: see [the sign table](three-body-square-signs.md).
- The Jacobian of the map belongs in the sampling weight, not in $A$: see [the estimator](mapped-state-energy-estimator.md).

**A force-squared correction** $-t\tau^3|\nabla V_\ell|^2/24$ was tried. At $t=1$ its size equals the total double-commutator term of the Takahashi-Imada split, Chin Eq. 5.6 (two factors of $1/48$). It did nothing measurable (F-049).

**In the code:** [the time and the potential](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-laws/laws.py#L15-L30), [the exported state](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-laws/export_laws.py#L19-L45), [the force term](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-laws/core_laws.py#L13-L22).

**Other problems** (our inference, not tested): on Hubbard the same principle is published as [propagator backflow](propagator-backflow.md).
