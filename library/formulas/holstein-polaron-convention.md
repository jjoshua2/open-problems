---
title: Holstein model on a chain, and its checks
origin: standard
source: bonca-1999
models: Holstein
status: checked
checked_how: Claude 2026-12-23: reran the 4-site case w 0.5 g 1 (-2.8343490235198, equal to our row and to the listed -2.8343) and the zero-hopping limit w 4 g 4 (-4, equal to -g^2/w)
code: holstein-exact-diagonalisation
experiments: E-140
added: 2026-12-23, Claude
---

$$
H=-t\sum_{\langle ij\rangle\sigma}(c^\dagger_{i\sigma}c_{j\sigma}+h.c.)+\omega\sum_i b^\dagger_ib_i+g\sum_i n_i(b^\dagger_i+b_i)
$$

$$
E(t=0)=-\frac{g^2}{\omega},\qquad E(g=0)=-2t,\qquad \lambda=\frac{g^2}{2t\omega}
$$

**Symbols:** $t=1$. No zero-point energy $\omega/2$ per site: a paper that keeps it is higher by $N\omega/2$. $g$ multiplies $b^\dagger+b$ directly, so $g=\omega\alpha$ if a paper writes the coupling as $\omega\alpha$. The limits are for one electron on a periodic chain. The strong-coupling rows on 30 sites are steps of 0.33 in $\lambda$.

**Holds when:** any truncation of the phonon space gives a strict upper bound, because it is a subspace of the full space. One electron on a ring has its ground state at zero momentum.

**In the code:** [one electron](https://github.com/jjoshua2/open-problems/blob/d81560ff01268602cc0a7cf8e934af3a05b85e28/qmbl-holstein-polaron/holstein1.py#L26-L64), [several electrons](https://github.com/jjoshua2/open-problems/blob/d81560ff01268602cc0a7cf8e934af3a05b85e28/qmbl-holstein-polaron/holstein_e.py#L25-L69).
