---
title: Electron-electron cusp in 2D and 3D, and how backflow breaks it
origin: standard
source: gori-giorgi-2004, lopez-rios-2006
models: HEG2D, HEG3D
status: mismatch
checked_how: Claude, 2026-12-23: the cusp values agree with a series solution and with Gori-Giorgi et al. Eqs. 3 and 5. But physics.md section 6.1 (commit 5b2a354f) says the cusp is exact by construction in our states, and that is wrong for like spins. Forced contacts on three capped states gave median like-spin slopes 0.480, 0.293 and 0.321 instead of 0.333.
code: contact-cusp-probe, spectral-capped-adapter
experiments: F-034, F-068, F-097, E-054, E-057, E-066
added: 2026-12-23, Claude
---

For a relative partial wave $R^\ell(1+\gamma R+\dots)$ in $\Psi$ (hartree, bohr):

$$
\gamma_{2D}=\frac{1}{2\ell+1},\qquad \gamma_{3D}=\frac{1}{2(\ell+1)} .
$$

| Pair | $\ell$ | 2D | 3D |
|---|---:|---:|---:|
| Unlike spins | 0 | 1 | 1/2 |
| Like spins | 1 | 1/3 | 1/4 |

**Backflow adds to the slope.** With $y_i=r_i+\sum_j\eta(r_{ij})\,r_{ij}$, a like-spin pair at distance $R$ enters the determinant with relative coordinate $R\,(1+2\eta(R))$, so apart from other electrons $\log|\Psi|-\log R$ gains the slope

$$
\frac{2\,\eta_\parallel'(0)}{1+2\,\eta_\parallel(0)} .
$$

The full expression with other electrons is on [its own page](contact-slope-after-flow.md). The like-spin $\eta$ must therefore have zero slope at contact. López Ríos et al., Appendix A 1, impose exactly this. Unlike spins need no constraint, because the odd parts average out.

**The mismatch in our notes.** In our Slater-Jastrow-backflow states $\eta=(r-L/2)^3\sum_la_lr^l$ with free $a_0,a_1$, so $\eta'(0)$ is not zero ([code](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/state_capped.py#L125-L152)). [physics.md sections 6.1 and 6.7](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md#L164-L166), and experiment F-097 which quotes it, only looked at the Jastrow.

| Capped state | $\eta_\parallel'(0)$ | Like-spin slope, median | Range over 16 contacts | Unlike |
|---|---:|---:|---:|---:|
| 21 polarized, $r_s=75$ | +0.0993 | 0.480 | 0.351 to 0.582 | |
| 37 polarized, $r_s=40$ | −0.0984 | 0.293 | 0.290 to 0.294 | |
| 42 balanced, $r_s=50$ | −0.0134 | 0.321 | 0.316 to 0.335 | 1.000 |

The note is right about unlike spins. Two older notes had already measured the like-spin defect (F-034, E-057), so its claim that nobody had tested the cusp is also out of date.

**The base states have it too, and in 3D it is large.** Slope added at a like-spin contact by patunz's published parameters, as a fraction of the correct slope (computed 2026-12-23 from the checkpoint files at `7ea9812`):

| Cells | Added slope / correct slope |
|---|---|
| 2D, 17 cells, $r_s$ 1 to 40 | −0.11 to +0.09 |
| 3D, 14 electrons, $r_s$ 0.1 to 6 | −10.5 to −1.2 |
| 3D, 14 electrons, $r_s$ 7 to 9 | −0.4 to +3.0 |
| 3D, 14 electrons, $r_s$ 30 to 90 | −0.30 to −0.08 |
| 3D, 38 and 54 electrons, $r_s$ 0.5 to 15 | −1.4 to +0.7 |

A slope of −1 or less means that the total slope vanishes or has the wrong sign. The energies stay valid upper bounds. Nobody has measured what a constrained $\eta_\parallel'(0)=0$ would gain in 3D.

**How much it matters:** very little for energies. In 2D at low density, contacts are so rare that fixing them is worth far less than a microhartree (F-068). The defect also isn't what the compression screen sees, which is a collective effect. It matters for local-energy spikes and for any claim that the cusp is exact.

**After a coordinate map** the slope also changes, because the input distance is a stretched output distance, for unlike spins too. The repair used in our tests has two parts, both with zero effect beyond short range:

$$
\eta_\parallel^*(R)=\eta_\parallel(R)-\eta_\parallel'(0)\,R\,(1-R/a)_+^3,\quad a=0.08\,r_s;\qquad
U_w(y)-U_w(x),\quad U_w=\sum_{i<j}\gamma_{ij}R_{ij}e^{-(R_{ij}/w)^2},\quad w=r_s/4 .
$$

With both, stored slope errors at $r_s=1$ and 15 fall below $2\times10^{-5}$. The second part alone makes like spins worse at 15. Most of the energy that $U_w$ saves at low density comes from ordinary distances, not from the contact.

**In the code:** [the patch](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-tangent/smooth_eta.py#L78-L85), [the probe](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-tangent/true_cusp.py#L9-L51).

**Changes:** 2026-12-23, O-11 Muse: own N=10 rs=10 test, patch restored contact slope 0.27638->0.27070 (target 0.2708); paired energy diff exactly 0 (no pair in patch range, 1600 configs). See log/2026-12-23-O-11-MUSE.md.
