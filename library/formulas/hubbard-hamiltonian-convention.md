---
title: Hubbard Hamiltonian, boundary signs, filling and energy per site
origin: standard
source: xu-2022
models: Hubbard
status: checked
checked_how: Claude 2026-12-23: verifier operator against an own operator on 2x3 (exact), own exact diagonalisation of 4x4 periodic 4+4 at U 8 gives QMBL's -16.46062675368178, and Eq. 1 and Table II of Xu 2022 read
code: verifier-lattice-scorer, hubbard-stripe-host-state, ed-hubbard-matrix-lanczos
experiments: E-129, E-130, V-102, F-133
added: 2026-12-23, Claude
---

$$
H=-\sum_{b=(i,j),\sigma}t_b s_b (c^\dagger_{i\sigma}c_{j\sigma}+h.c.)+U\sum_i n_{i\uparrow}n_{i\downarrow}
$$

$$
E_{site}=\frac{E}{N},\qquad n=\frac{N_\uparrow+N_\downarrow}{N},\qquad \delta=1-n,\qquad E_\infty=\frac{U N_\uparrow N_\downarrow}{N}
$$

**Symbols:** $t=1$ is the energy unit. Each bond is counted once. $s_b=-1$ only on a bond that wraps an antiperiodic axis. No chemical potential, no shift of the $U$ term. Site $i=x l_y+y$. A configuration lists the $N$ down occupations first, then the $N$ up ones. `Nf` in an instance file is the number of electrons **per spin**. $t_2$ enters as $-t_2$ on the diagonals, which the verifier's authors say is still to be confirmed against VarBench.

**8x48 cell:** `rectangular-8x48_384_P_176_8` is 176+176 electrons, $n=0.9167$, $\delta=1/12$, $U=8$, periodic both ways. The stripes run along the 48 direction.

**Compared with Xu et al. 2022:** same Hamiltonian (their Eq. 1, with the pinning field off), same filling, fully periodic. No unit or shift problem. Their Table II energies come from constrained-path AFQMC: a mixed estimate, **not an upper bound**. A variational energy above them is no failure, and one below them is not a contradiction.

| 48x8, charge period | energy per site |
|---|---|
| 6 (half filled) | -0.6821(2) |
| 8 (two thirds filled) | -0.6854(2) |
| 12 (filled) | -0.6852(2) |

**Wrong label in our entry:** the README of [#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138) gives -0.6854 as the half-filled stripe with period 6. That value belongs to period 8. The numbers and the quoted gap are right. Our own state has charge period 12, so its natural partner is -0.6852.

**Per spin or per site:** [physics.md section 7](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) calls 3x3 with 4+4 "filling 0.89" and the 8x48 target "filling 0.46" and treats them as different regimes. The first is per site, the second per spin. Per site they are 0.889 and 0.917, so the small cluster is close to the target.

**In the code:** [operator](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/hamiltonians.py#L379-L419), [bonds](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/hamiltonians.py#L48-L90).
