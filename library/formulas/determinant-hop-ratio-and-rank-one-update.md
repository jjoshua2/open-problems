---
title: Determinant ratio for one hop, and the rank-one updates
origin: standard
source: 
models: Hubbard, tJ
status: checked
checked_how: Claude 2026-12-23: 18 electrons on 40 sites with random orbitals, ratio equal to the full determinant to 13 digits, updated W and inverse equal to recomputed ones to 1e-14
code: hubbard-stripe-host-state
experiments: E-130, E-132
added: 2026-12-23, Claude
---

$$
W=M A^{-1},\quad A=M[occ,:],\qquad R=\frac{\det A'}{\det A}=W_{j\ell}
$$

$$
W'_{pk}=W_{pk}-\frac{W_{p\ell}}{W_{j\ell}}\left(W_{jk}-\delta_{\ell k}\right),\qquad
A'^{-1}=A^{-1}-\frac{A^{-1}e_\ell (u^TA^{-1})}{1+u^TA^{-1}e_\ell},\quad u=M_j-A_\ell
$$

**Symbols:** $M$ is sites times orbitals, electron number $\ell$ sits on site $i$ and hops to $j$. $W$ has one row per site and one column per electron, so all hop ratios are table lookups.

**The sign everyone trips on:** $R$ assumes row $\ell$ is replaced in place. NetKet and the verifier order the occupied sites. Multiply by $(-1)^{n_{between}}$, the number of same-spin electrons strictly between $i$ and $j$. In the local energy the same sign appears in the matrix element of $c^\dagger_jc_i$, so the two cancel and $-t W_{j\ell} e^{\Delta J}$ is right without any sign.

**Cost:** ratio $O(1)$, update of $W$ $O(NN_e)$, against $O(N_e^3)$ for a new determinant. Rebuild $W$ from time to time, and always when $|R|$ is small.

**In the code:** [ratio with parity](https://github.com/jjoshua2/open-problems/blob/b8b8a32967aacb6a0501fe0862233fce6d960231/qmbl-hubbard-8x48/host_state.py#L171-L193), [local energy](https://github.com/jjoshua2/open-problems/blob/b8b8a32967aacb6a0501fe0862233fce6d960231/qmbl-hubbard-8x48/host_state.py#L341-L385).
