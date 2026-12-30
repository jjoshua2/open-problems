---
title: Remove bond contacts and second harmonic leakage from a square-shell sixth harmonic
origin: ours
source:
models: HEG2D
status: derived
checked_how: Full ordered distinct enumeration at 21 particles, orthogonality, quarter-turn covariance and a finite free determinant check
code: exchange-calibrated-shell-order
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

For one representative of each pair $\pm k$ and normalized weights $w_k$, form a bond $B_{ij}=\sum_k w_k c_k\cos(k\cdot(X_i-X_j))$. For even angular harmonic $m$ take $c_k=e^{im\phi_k}$. On a square grid harmonics at 2 and 6 can overlap. To isolate a probe remove the weighted least-squares projection onto both $e^{\pm2i\phi_k}$ from $e^{6i\phi_k}$ and normalize the residual in the same weighted norm. A zero residual means these directions cannot resolve the desired angular information.

For $B=\sum_{i<j}B_{ij}$ and $b_i=\sum_{j\ne i} B_{ij}$ the mean product over ordered disjoint bonds is
$$\frac{4}{(N)_4}(|B|^2-\sum_i |b_i|^2+\sum_{i<j}|B_{ij}|^2).$$
Incident edges share one vertex and the identical edge is counted twice in the middle term. Subtract the product of the ensemble means of the bonds for the connected moment. Under exact square symmetry both means vanish by the quarter-turn sign. Disjoint bonds can still be close. A fixed cell alone does not determine long-range orientational order. A 3D version would need a new spherical harmonic projection.
