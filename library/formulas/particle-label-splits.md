---
title: Splitting squares and triple products by the number of distinct electrons
origin: ours
source: 
models: HEG2D
status: derived
checked_how: Claude, 2026-12-23: both identities checked against brute-force sums over all labels (7 particles for the first, 26 for the second), exact to rounding. Compared with test_partition.py and extract.py lines 18 to 56.
code: response-polynomials
experiments: E-046, E-047, F-039, F-054
added: 2026-12-23, Claude
---

**Squared displacement and its derivative.** With $D_i=\sum_jd_{ij}$, $d_{ji}=-d_{ij}$, $J_{ij}=\partial d_{ij}/\partial(x_i-x_j)$, and for each pair $u=2d_{ij}$, $w_k=d_{ik}-d_{jk}$, $W=\sum_{k\ne i,j}w_k$:

$$
|D|^2=\underbrace{2\sum_{i<j}|d_{ij}|^2}_{\text{two electrons}}+\text{three electrons},
\qquad D^THD=\sum_{i<j}(u+W)^TJ_{ij}(u+W),
$$

| Distinct electrons | Part of $D^THD$ for each pair |
|---|---|
| 2 | $u^TJu$ |
| 3 | $2u^TJW+\sum_kw_k^TJw_k$ |
| 4 | $W^TJW-\sum_kw_k^TJw_k$ |

Sum the periodic images of one neighbour before squaring, or the counting is wrong.

**Triple products of density waves.** For $q+k+l=0$, charge density $C$ and spin density $S$, each normalized by $1/\sqrt N$, the part of $\mathrm{Re}\,C(q)S(k)S(l)$ in which at least two of the three labels are equal is

$$
\frac{|C(q)|^2+|S(k)|^2+|S(l)|^2-2}{\sqrt N} .
$$

**Use:** a gain from a "three-body" or "four-body" feature can be a pair effect in disguise. Refit the lower orders in both arms before you call it many-body (E-046, E-047).

**In the code:** [fast sums](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-curvature/curvature.cpp), [brute-force test](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-curvature/test_partition.py#L6-L40), [spin triple](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-spin-charge/distinct_signed.py#L14-L56).
