---
title: Three-electron angular features S(m,w) in 2D, and their spin split
origin: ours
source: kwon-1998, holzmann-2003
models: HEG2D
status: mismatch
checked_how: Claude, 2026-12-23: all 60 features equal explicit sums over distinct triples to 5e-16; the 60 have rank 45. The code is right. The texts of PRs 134 and 139 are not: they present a three-body Jastrow and joint optimization, and all 60 coefficients in both checkpoints are exactly zero
code: angular-jastrow-features-2d, gated-angular-upgrade-states
experiments: V-067, V-069, V-071, F-130, E-092, E-094
added: 2026-12-23, Claude
---

$$
S_{m,w}=-\frac1N\sum_i\sum_{j\ne k}g_w(r_{ij})g_w(r_{ik})\left(\frac{r_{ij}r_{ik}}{w^2}\right)^m\cos m(\theta_{ij}-\theta_{ik})
=-\frac1N\sum_i\left[|Z_i|^2-\sum_{j\ne i}|z_{ij}|^2\right]
$$

$$
z_{ij}=g_w(r_{ij})\left(\frac{x_{ij}+iy_{ij}}w\right)^m,\quad Z_i=\sum_{j\ne i}z_{ij},\quad g_w(r)=e^{-r^2/2w^2}\left(1-\frac{r^2}{L_c^2}\right)^3\ (r<L_c)
$$

$$
\text{spin split: }S^{pp}\ (\text{both neighbors like }i),\quad S^{aa}\ (\text{both unlike}),\quad S^{pa}=-\frac2N\sum_i\mathrm{Re}\,Z^p_i\bar Z^a_i,\qquad S^{pp}+S^{aa}+S^{pa}=S
$$

**Symbols:** $m\in\{1,2,3,4,6\}$, $w\in\{1.2,2,3\}\,r_s$, $L_c=L/2$. $\log|\Psi|$ gets $\sum c_{m,w}S_{m,w}$. **Mind the minus sign and the $1/N$**: PR texts often leave them out. A positive $c$ penalizes angular order of that kind.

**Holds when:** periodic, two continuous derivatives (cut at $L_c$), no change of the nodes or of the contact slopes.

**Watch out for**
- **The usual set of 60 has only 45 independent directions,** because it holds the 15 blind sums and all 45 split ones. Fit the 45. The states of [#74](https://github.com/quantum-many-body-leaderboard/open-problems/pull/74), [#75](https://github.com/quantum-many-body-leaderboard/open-problems/pull/75), [#76](https://github.com/quantum-many-body-leaderboard/open-problems/pull/76), [#78](https://github.com/quantum-many-body-leaderboard/open-problems/pull/78), [#79](https://github.com/quantum-many-body-leaderboard/open-problems/pull/79), [#130](https://github.com/quantum-many-body-leaderboard/open-problems/pull/130), [#135](https://github.com/quantum-many-body-leaderboard/open-problems/pull/135), [#142](https://github.com/quantum-many-body-leaderboard/open-problems/pull/142) keep the blind ones at zero. The refits in [#41](https://github.com/quantum-many-body-leaderboard/open-problems/pull/41), [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43), [#48](https://github.com/quantum-many-body-leaderboard/open-problems/pull/48) and the transferred states of [#66](https://github.com/quantum-many-body-leaderboard/open-problems/pull/66), [#77](https://github.com/quantum-many-body-leaderboard/open-problems/pull/77), [#131](https://github.com/quantum-many-body-leaderboard/open-problems/pull/131), [#132](https://github.com/quantum-many-body-leaderboard/open-problems/pull/132), [#133](https://github.com/quantum-many-body-leaderboard/open-problems/pull/133), [#136](https://github.com/quantum-many-body-leaderboard/open-problems/pull/136), [#137](https://github.com/quantum-many-body-leaderboard/open-problems/pull/137) use all 60, so single coefficients there mean nothing.
- **[#134](https://github.com/quantum-many-body-leaderboard/open-problems/pull/134), [#139](https://github.com/quantum-many-body-leaderboard/open-problems/pull/139) contain no three-body term.** Their `c3` is 60 zeros and their plane-wave numbers equal the 42-electron source exactly, so the optimization step was not taken. They are plain transferred base states.
- **$m=0$ is not always unsafe.** F-130 says every submitted state leaves the scalar terms out because they fail the compression test. [#38](https://github.com/quantum-many-body-leaderboard/open-problems/pull/38), [#40](https://github.com/quantum-many-body-leaderboard/open-problems/pull/40) carry fitted $m=0$ numbers and pass a small rerun: on 48 draws of ours the largest $B$ is $-35.9$ and $-94.6$ at $c=0.85$ and falls further down to $c=0.08$, but it is 80 to 1200 weaker at the small end than with the three numbers set to zero. The danger is their sign and size, so rerun the screen whenever they are fitted.
- In polarized cells only the blind set exists.

**In the code:** blind [features3.py](https://github.com/jjoshua2/open-problems/blob/02b5cea53e2e459f139136103f1ed5338f3d6322/qmbl-heg2d-three-body/features3.py#L14-L32), split [features_spin3.py](https://github.com/jjoshua2/open-problems/blob/13e1dad8e8c6932700b3b6ffae176c3cbb9ed58b/qmbl-heg2d-classic-transfer/square_26_P_13_13_5/features_spin3.py#L17-L41).
