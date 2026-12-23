---
title: Constraining backflow coefficients for zero like-spin contact slope
origin: ours
source: pair-cusp-with-backflow
models: HEG3D, HEG2D
status: derived
checked_how: Muse, 2026-12-23: symbolic derivative and finite-difference check eta'(0)=0 to 2e-10 for L=4,8 (branch n08-like-spin-cusp-muse, commit f8777d5320cc79ccbdb29d274921bc4d54abf1de)
code:
experiments: N-08, F-068, F-097
carries_to: Hubbard
carry_tried: no
added: 2026-12-23, Muse
---

For $\eta(r)=(r-L/2)^3(a_0+a_1r+a_2r^2)$,

$$\eta'(0)=3(L/2)^2a_0-(L/2)^3a_1,\qquad \eta'(0)=0\iff a_1=6a_0/L.$$

**Symbols:** $r$ pair distance, $L$ cell length, $a_i$ backflow coefficients; hartree/bohr units as in [pair-cusp-with-backflow](pair-cusp-with-backflow.md).

**Holds when:** eta has exactly this polynomial form; higher coefficients a2... do not enter eta'(0). Minimal Euclidean coefficient projection onto the constraint: subtract $g(g\cdot a)/(g\cdot g)$ with $g=(3(L/2)^2,-(L/2)^3)$ acting on $(a_0,a_1)$.

**In the code:** research/n08-like-spin-cusp/test_n08.py on branch n08-like-spin-cusp-muse at f8777d5320cc79ccbdb29d274921bc4d54abf1de. Energy effect at sc_66 rs 1/5 not measured (inconclusive, N-08 log).

**Other problems** (our inference, not tested): lattice backflow with polynomial radial factors could impose analogous contact constraints, but lattice cusp conditions differ.
