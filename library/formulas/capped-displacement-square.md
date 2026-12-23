---
title: Smooth cap for the positive squared-displacement Jastrow term
origin: ours
source: 
models: HEG2D
status: derived
checked_how: Claude, 2026-12-23: bound and smoothness checked by hand; formula compared with state_capped.py lines 153 to 155 and state_capped26.py line 26. Same expression in both.
code: spectral-capped-adapter
experiments: E-049, E-050, E-089, E-090, V-053, F-095
added: 2026-12-23, Claude
---

$$
C(W)=W-v+\frac{v}{\sqrt{1+(v/4)^2}},\qquad v=\max(W-4,0),\qquad W_i=\tfrac12 w\,|F_i|^2 .
$$

**Symbols:** $F_i$ sum of the pair backflow displacements of electron $i$ (bohr), $w$ the fitted coefficient (bohr$^{-2}$, positive in our extended states). $\sum_iC(W_i)$ is added to $\log|\Psi|$.

**Properties:** equal to $W$ up to 4, two continuous derivatives, never above 8. So the whole term is at most $8N$ in $\log|\Psi|$.

**Why it is needed:** the displacements of close electrons add up, so without the cap $\sum_iW_i$ can grow like $N^3$ on clustered configurations and beat the determinant.

**Holds when:** the threshold 4 is a design choice, set above the largest value seen in ordinary draws. It bounds this term only. The total can still be made tighter with a second cap on the sum (E-050).

**In the code:** [general adapter](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/state_capped.py#L153-L155), [26-electron version](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/state_capped26.py#L16-L27).
