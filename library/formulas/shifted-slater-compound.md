---
title: Remove the inverse pole of a two-row Slater correction
origin: ours
source:
models: HEG2D
status: derived
checked_how: Four-particle signed permutation polynomial through a rank loss, six offsets, value and first two derivatives, then two shifts on the polarized 21-electron liquid
code: shifted-slater-traces
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

For determinant matrix $M$, orbital derivatives $D_a$ and weights $W_{ijab}$ let
$$Q(X,Y)=\frac12\sum_{ijab}W_{ijab}(X_{aii}Y_{bjj}-X_{aij}Y_{bji}).$$
The corrected determinant is $\det M[1+Q(DM^{-1},DM^{-1})]$. Expand in two replaced rows to see that it is polynomial. Choose fixed $u,v$ making $A=M+uv^T$ nonsingular, and set $d=1-v^TA^{-1}u$, $H=DA^{-1}$, $J_a=(H_a u)v^TA^{-1}$. The determinant lemma and $DM^{-1}=H+J/d$ give
$$\det A\,[d(1+Q(H,H))+Q(H,J)+Q(J,H)].$$
The apparent pole cancels because all $J_a$ have the same right factor, hence $Q(J,J)=0$. This formula extends through a single rank loss. Differentiate with the shift fixed. A genuine zero of the corrected state can still make a local energy singular. Transfer to 3D follows from the index algebra, without a measured 3D energy test.
