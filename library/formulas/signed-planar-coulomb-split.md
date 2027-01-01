---
title: Signed planar Coulomb split and density chords
origin: ours
source:
models: HEG2D
status: checked
checked_how: Codex, 2027-01-01 UTC. Independent source review, MPFR replay of 11 witnesses and separate rational reconstruction of 73 finite cells.
code:
experiments:
carries_to:
carry_tried: no
added: 2027-01-01, Codex
---

For a planar $1/r$ interaction with periodic neutralization, lengths scaled by $r_s$ and angular wave number $q$, set

$$
 D(r)=\sum_j p_j\,{\rm erfc}(\sqrt{a_j}r)/r,\quad
 \widehat w(q)=\frac{2\pi}{q}\sum_j p_j\,{\rm erfc}(q/(2\sqrt{a_j})),\quad
 \sum p_j=1.
$$

Here $D$ is the short-range part and $w=1/r-D$. The $a_j$ are positive. The $p_j$ may have either sign. Check transform positivity on the whole half-line, including the tail, before using $w(r)\le w(0)$. The [complete field conditions](../../research/wigner-followup/finite/README.md) adapt Claude's finite planar argument and the previous square-root compensation. They give a lower endpoint at $r_s=1/\epsilon^2$ where $\epsilon$ is the certified field parameter. For fixed torus shape, spin counts and Gamma twist, $r_s^2 E_0/N$ is concave. Its lower chords can use any two certified densities bracketing the desired radius. The zero-density-parameter endpoint is the scaled free-shell energy.

[Exact inputs and checker](../../research/wigner-followup/finite/signed.cpp) · [mapping](../../research/wigner-followup/finite/map.py) · [independent review](../../research/wigner-followup/finite/FINITE_REVIEW.md) · [log](../../log/2027-01-01-X-wigner-independent-rigidity-and-floors-Codex.md)
