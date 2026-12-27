---
title: Star14 periodic image reduction and reuse of the first two charge moments
origin: ours
source:
models: HEG3D
status: derived
checked_how: Codex compared the 8-image evaluator against a 27-image NumPy calculation with explicit neighbor exclusions on 60 rows at 14/30, 2026-12-27
code: star14-evaluator, star14-paired
experiments:
experiment_log: X-heg14-star-pair
carries_to: HEG2D
carry_tried: no
added: 2026-12-27, Codex
---

The [neighbor star contractions](neighbor-star-contractions.md) sum distinct particle labels. Here a cutoff can exceed half the box length. One nearest image then misses contributions. Counting different images of one particle as distinct neighbors also changes the result.

**Geometry**

For $N=14$ electrons in the cubic Γ cell at $r_s=30$, use $x=R/r_s$ with Cartesian positions $R$ in bohr and side $L=(4\pi N/3)^{1/3}$. For center $i$ and neighbor $j$, reduce $d=x_i-x_j$ componentwise into $[-L/2,L/2]$. Define $\sigma(t)=1$ for $t\ge0$ and $-1$ otherwise. Sum the eight displacements

$$
y_\alpha=d_\alpha-L\sigma(d_\alpha)b_\alpha,\qquad
b\in\{0,1\}^3 .
$$

For cutoff $c<L$ any omitted image has at least one component of magnitude $\ge L$. At a half-cell tie the two retained images exchange order. At zero displacement the alternate component is outside support. The two radial windows $(a,c,\delta)$ use

$$
(\sqrt{2\pi/\sqrt3},3.3,1),\qquad
(a_2,2.4,2.4-a_2),\qquad a_2=\tfrac{\sqrt3}{2}(8\pi/3)^{1/3}.
$$

Here $a$ sets the radial scale and $\delta$ the switching width. With $r=|y|$, $z=(r/a)^2$, $t=\operatorname{clip}((c-r)/\delta,0,1)$, set $f=z^3 e^{3(1-z)}t^3(10-15t+6t^2)$. Accumulate $w_j=\sum_y f$ and $B_j=\sum_y f y/r$ **per particle**, taking a zero contribution at $r=0$. For the quadrupole use $\sqrt{3/2}\sum_y f(yy^T/r^2-I/3)$ with $I$ the 3D identity. All three vanish on the self label.

**One calculation of the broad window**

For any neighbor feature $X_j$ and spectator weight $v_j$, define

$$
D(X,v)=\sum_i\sum_{j\ne k}(X_j\cdot X_k)
\left(\sum_\ell v_\ell-v_j-v_k\right).
$$

The inner labels are neighbors of $i$. This removes both chosen labels from the spectator sum. For the first window the older two charge features are exactly $m=(D(w,w),D(B,w))$. They already occupy entries 0 and 1 of the 22-component vector $F$ stacking the two windows. Both fitted corrections remain active, with separate centers and coefficients from the checkpoint. Set $h=(m-\mu_{\rm shell})\cdot p_{\rm shell}$ and $v=(F-\mu_{\rm star})\cdot p_{\rm star}$, where $\mu$ denotes the stored centers and $p$ the corresponding weights. Their combined contribution to $\log|\Psi|$ is

$$
\tfrac12\log(1+2h+2h^2)+\operatorname{asinh}v+
\tfrac16\left(v/\sqrt{1+v^2}\right)^3 .
$$

See [log gates](bounded-log-gates.md) for the last two terms. The positive factors preserve this determinant's nodes. The #52 and Star14 determinants themselves differ.

**Checks and reuse**

Compare [the reduced sum and shared moments](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/state14.py#L272-L318) with [the independent image and spectator sums](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/reference14.py#L191-L248). In [X-heg14-star-pair](../../log/2026-12-27-X-heg14-star-pair-Codex.md) all signs agreed and the maximum absolute discrepancy in the full log magnitude was $5.33\times10^{-14}$. This tests this checkpoint, with four base configurations and their transforms.

Our inference for HEG2D is that four images suffice in an orthogonal box with cutoff below each side length. Skew cells need a separate distance bound. The 14/30 weights and centers are empirical.
