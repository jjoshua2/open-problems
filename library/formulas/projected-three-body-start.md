---
title: Three-body field with its pair part projected out, and a starting coefficient that needs no fit
origin: ours
source: kwon-1993, holzmann-2003
models: HEG2D, HEG3D
status: derived
checked_how: field algebra, quartic and rule coefficients in the evaluator tested numerically by Claude, 2026-12-23; the two constants are an empirical fit, not derived
code: three-body-patch
experiments: V-093, V-012, E-156, E-155, F-016, F-118, F-119, F-111, V-101, V-086, F-108, F-032, E-117, E-028
added: 2026-12-23, Claude
---

$$
h=u\,(1-t)_+^3\,(t-a),\quad u=\frac{x}{3},\quad t=|u|^2,\qquad F_\perp=F-P^T\left(G_{PP}+\epsilon\,\mathrm{diag}\,G_{PP}\right)^{-1}G_{PF}
$$

$$
G_{ij}=K\langle\nabla F_i\cdot\nabla F_j\rangle,\quad K=\frac{5\times10^5}{N r_s^2},\qquad \Delta\log|\psi|=L\big(\lambda(F_\perp-\langle F_\perp\rangle)\big),\qquad a=\frac2{d+1},\quad\lambda=\frac{r_s}{d+1}
$$

**Symbols:** $F=Z[h]$ from [distinct-neighbor-field](distinct-neighbor-field.md), $x$ the minimum image pair vector in units of $r_s$, $P$ ten smooth pair sums (five powers, with and without the pair spin sign), $\epsilon=0.006$, $K$ in µHa per electron, $L$ a [bounded gate](bounded-log-gates.md) of scale $1.5N/N_0$. Averages are over the parent's $|\psi|^2$.

**Holds when:** the parent is a balanced Slater-Jastrow-backflow fluid that has no similar field yet, and the cell is wide enough for a cutoff of $3r_s$. The constants were read off fits at 2D triangular 64 electrons, 2D squares and the 3D 54-electron cube, $r_s$ 30 to 120. They are tied to the cutoff 3 and the power 3. They are not universal (F-118), they fail on crystals (F-119), and the unprojected field raises the energy (F-016). A dressed parent needs a smaller step or none.

**Solve instead of guess.** With $q=0.42-a$ and $X=(q^2,2q,1)$ the best shape at fixed pair span solves $2B'Q-BQ'=0$ with $B=b^TX$, $Q=X^TSX$ and $\lambda=-B/Q$. The degree five terms cancel, so it is a quartic (E-156).

**In the code:** field, projection and gate [exchange/patch.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/exchange/patch.py#L10-L53), quartic [exchange/quartic.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/exchange/quartic.py#L4-L19). `patch.frozen(d, n, rs)` gives the no-fit version. Its stored coefficients equal $\lambda(q^2,2q,1)$ with the two constants above.
