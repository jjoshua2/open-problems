---
title: Cross-width three-electron and bounded four-electron Jastrow features in 2D
origin: ours
source:
models: HEG2D
status: checked
checked_how: Claude, 2026-12-23: PR 39 text compared with features_ext.py line by line. Families, counts and saturation agree. The text leaves out the overall minus sign, the 1/N and the division of the cross-width terms by both scales
code: angular-jastrow-features-2d, gated-angular-upgrade-states, bounded-field-states-2d
experiments: V-068, E-092, E-093, E-094
added: 2026-12-23, Claude
---

$$
X_{m,w_1w_2}=-\frac1{N\,s_{m,w_1}s_{m,w_2}}\sum_i\left[\mathrm{Re}\,Z_i^{m,w_1}\bar Z_i^{m,w_2}-\sum_{j\ne i}g_{w_1}g_{w_2}\left(\frac{r_{ij}^2}{w_1w_2}\right)^m\right]
$$

$$
\tilde Z=\frac{Z}{\sqrt{s^2+|Z|^2}},\qquad
B_{m_1m_2,w}=-\frac1N\sum_i\mathrm{Re}\,\tilde Z^{m_1}_i\tilde Z^{m_2}_i\overline{\tilde Z^{m_1+m_2}_i},\qquad
Q_{m,w}=-\frac1N\sum_i|\tilde Z^{m}_i|^4,\qquad s_{m,w}=3\,e^{-2/w^2}\left(\frac2w\right)^m
$$

**Symbols:** $Z^{m,w}_i$ as in [the angular features](angular-neighbor-features-2d.md), $w$ in units of $r_s$ in the formula for $s$. $s$ is three times the size of one neighbor at $2r_s$. Fifteen terms each: $X$ for $m\in\{1,2,3,4,6\}$ and three width pairs, $B$ for $(m_1,m_2)=(1,1),(1,2),(2,2),(2,4),(3,3)$ and three widths, $Q$ for five $m$ and three widths.

**Bounds:** $|\tilde Z|<1$, so every $B$ and $Q$ is between $-1$ and $1$ and their total is at most the sum of the absolute coefficients. $X$ is not bounded.

**Not pure four-electron terms:** $B$ and $Q$ are not cleaned of repeated neighbors. $B$ also has two- and three-electron parts, $Q$ all orders.

**Size of the numbers:** fitted coefficients reach the hundreds (731 at 21 electrons, $r_s=40$) because of the $1/N$ and because neighboring features nearly cancel. Use strong regularization and never copy single values.

**In the code:** [features_ext.py](https://github.com/jjoshua2/open-problems/blob/02b5cea53e2e459f139136103f1ed5338f3d6322/qmbl-heg2d-three-body/features_ext.py#L17-L136).
