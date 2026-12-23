---
title: Charge and spin bispectrum: three density waves that close a triangle
origin: ours
source:
models: HEG3D, HEG2D
status: mismatch
checked_how: the identities and the evaluator are right. The description is not: _bisp8_geometry and _css6_geometry in cycles/grok.py (lines 12 to 63) call their 28 and 46 groups O_h orbits, but they group by squared lengths only. Enumeration by Claude, 2026-12-23, gives 29 and 49 orbits. The state is still valid and symmetric, it just ties 1 and 3 coefficients
code: moved-node-evaluators
experiments: V-096, E-113, E-122, E-108
carries_to: Hubbard, tJ
carry_tried: no
added: 2026-12-23, Claude
---

$$
B_{ccc}=\mathrm{Re}\,\rho_c(q_1)\rho_c(q_2)\rho_c(q_3),\qquad B_{css}=\mathrm{Re}\,\rho_c(q_1)\rho_s(q_2)\rho_s(q_3),\qquad q_1+q_2+q_3=0
$$

With three different electrons only (exact):

$$
T_{ccc}=\rho_c\rho_c\rho_c-\sum_{a}|\rho_c(q_a)|^2+2N,\qquad
T_{css}=\rho_c\rho_s\rho_s-|\rho_c(q_1)|^2-|\rho_s(q_2)|^2-|\rho_s(q_3)|^2+2N
$$

**Symbols:** $\rho_c(q)=\sum_je^{iq\cdot x_j}$, $\rho_s(q)=\sum_j\sigma_je^{iq\cdot x_j}$, $\sigma_j=\pm1$. $q$ are reciprocal vectors of the cell. Each symmetry class is averaged and gets one coefficient inside the [cap](bounded-log-gates.md).

**Holds when:** $N$ is small enough that a few shells matter. It helped the 3D 14-electron cells at every density tried and failed on the 2D 26-electron cell (V-096). The raw products contain pair terms, which the $T$ versions remove. That did not clearly beat the raw ones (E-122).

**Where the count is off.** Three squared lengths fix a triangle's shape but not its orientation in the cube. The labels that merge different orbits are (2,5,5) in the charge set, and (2;5,5), (5;2,5), (5;5,6) in the charge-spin-spin set, where the number before the semicolon belongs to the charge wave. The merged orbits have unequal sizes, 12 and 24 triangles for the first. The entries that use this code (#49, #50, #51, #65) are unaffected as wavefunctions. Splitting the merged classes gives up to four more symmetric coefficients to fit. The smaller set used in `cycles/triangle.py` stops at squared length 4, where labels and orbits agree.

**In the code:** groups [cycles/grok.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/cycles/grok.py#L12-L63), values and gradients [cycles/triangle.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/cycles/triangle.py#L3-L20).

**Other problems** (our inference, not tested): on a stripe the natural triangle is two spin waves and one charge wave, because the charge period is half the spin period.
