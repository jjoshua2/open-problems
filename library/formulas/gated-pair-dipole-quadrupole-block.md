---
title: The 30-term pair, dipole and quadrupole block behind a logarithmic gate
origin: ours
source: kwon-1998
models: HEG2D, HEG3D
status: checked
checked_how: Claude, 2026-12-23: all 30 features equal explicit pair and triple sums to 5e-15 (PR 48 code), kernels and gate as in the PR text. Not in the text: the gate has no upper bound
code: gated-angular-upgrade-states, three-body-patch, rs30-packaged-square-states
experiments: E-092, E-093, F-096, V-012, E-118, V-093, E-097
added: 2026-12-23, Claude
---

$$
h_k=(1-t)_+^3(t-0.42)^k,\qquad u=\frac{d_{ij}}{3r_s},\quad t=|u|^2,\qquad W=(h_0,\,h_1,\,\sigma h_0,\,\sigma h_1)
$$

$$
F=\Big\{\sum_{i<j}h_k,\ \sum_{i<j}\sigma h_k\Big\}_{k=0..4}\cup\Big\{\sum_i\sum_{j\ne l}W^a_{ij}K_\ell(u_{ij},u_{il})W^b_{il}\Big\}_{a\ge b,\ \ell=1,2},\quad
K_1=u\cdot u',\ \ K_2=(u\cdot u')^2-\frac{tt'}d
$$

$$
\log|\Psi|\mathrel{+}=s\,\ell_2\!\left(\frac{c\cdot F+c_0}s\right),\qquad \ell_2(z)=\mathrm{asinh}\,z+\frac{q^3}6+\frac{7q^5}{40},\quad q=\frac z{\sqrt{1+z^2}}
$$

**Symbols:** $\sigma=\pm1$ like or unlike spins, $d$ the dimension, $s=2$ in the refitted entries and $3$ in the first patch. Count: $5+5$ pair, $10$ dipole, $10$ quadrupole. The 23-number patch is the same without $K_2$: 20 coefficients, offset, $s$, order.

**The gate does not cap anything.** $\ell_2(z)=z+O(z^7)$ and then grows like $\log 2z$. PR texts call it "bounded" or "saturation". It turns a runaway sum into a power law, which was enough in our screens and is not a proof. For a true cap use the sixth-root form in [bounded-log-gates](bounded-log-gates.md).

**Range:** all of it ends at $3r_s$, so the cell side must be at least $6r_s$, which means 12 electrons or more in 2D. $(1-t)^3$ gives two continuous derivatives. The dipole part alone is the [distinct-neighbor field](distinct-neighbor-field.md) for four radial shapes.

**What paid:** in the refits the gain came from the pair and dipole parts and from refitting old coefficients. The quadrupole part alone gave nothing at 42 electrons (F-096).

**Fixed base or not:** [#38](https://github.com/quantum-many-body-leaderboard/open-problems/pull/38), [#40](https://github.com/quantum-many-body-leaderboard/open-problems/pull/40), [#48](https://github.com/quantum-many-body-leaderboard/open-problems/pull/48) keep the patunz base to the last digit. [#41](https://github.com/quantum-many-body-leaderboard/open-problems/pull/41) says so too, but its base differs from the patunz file: the like-spin backflow numbers by 95 percent (in norm), the plane-wave numbers by 5 percent, the rest by about 1 percent or less. What was frozen is the refitted base of our own earlier pairing entry.

**In the code:** [state.py of #48](https://github.com/jjoshua2/open-problems/blob/346dc6c633368475e043d4920df22d02e38c9b5b/qmbl-heg2d-42b20-upgrade/state.py#L65-L92), patch form [state.py of #146](https://github.com/jjoshua2/open-problems/blob/9b8000ba968a8c39308738c109662c271e4d9616/qmbl-heg2d-114-30-exchange/state.py#L87-L107).
