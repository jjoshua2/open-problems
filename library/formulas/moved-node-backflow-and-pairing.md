---
title: Backflow and pairing terms that move the nodes of the 14- and 26-electron states
origin: ours
source: kwon-1998, holzmann-2003
models: HEG3D, HEG2D
status: derived
checked_how: read against the evaluator line by line; periodicity, translation, exchange sign and spin swap of the packaged states tested numerically by Claude, 2026-12-23; energy effect not re-measured
code: moved-node-evaluators
experiments: V-098, V-097, V-099, V-080, V-105, F-106, F-128, F-129, F-105, F-104, E-110, E-123, E-124, E-125, E-024, F-125, F-127
added: 2026-12-23, Claude
---

$$
y=y^0+\sum_ca_cB_c(x)+\sum_{w,c}b_{wc}F_{wc}(x)+\sum_{w,c}d_{wc}F_{wc}(y^0),\qquad F_{wc,i}(x)=\sum_{j\in c,\,j\ne i}e^{-t_6(x_{ij})/w^2}\,\nabla t_6(x_{ij})
$$

$$
M_{ij}=\sum_{q\ \mathrm{occupied}}\cos q\cdot(y_i-y_j)+\sum_{s=1}^{3}\lambda_s\sum_{q\in s}\cos q\cdot(y_i-y_j),\qquad i\ \text{up},\ j\ \text{down}
$$

$$
y'_{i,a}=y_{i,a}+\frac{h}{k}\,b_i\sum_jb_j\sin k(x_{i,a}-x_{j,a})\qquad\text{(collective, first shell)}
$$

**Symbols:** $y^0=x+B_p+B_a$ is the original backflow, split into parallel and antiparallel parts ($c$). Widths $w$ are 0.48, 0.68, 0.95, 1.35 for the first field and 0.68, 0.95 for the second. The sums in $M$ run over all $q$ in a shell, both signs. $s$ are the first three empty shells. $b_i=1$ for a charge wave and $\sigma_i$ for a spin wave. $h$ is dimensionless, $k=2\pi/L$. $t_6$ is in [periodic-distance-and-gaussian-field](periodic-distance-and-gaussian-field.md). Slater orbitals are evaluated at $y$, the Jastrow stays at $x$.

**Holds when:** both spins have the same closed shell. With $\lambda_s=0$, $\det M$ is the product of the two real-orbital determinants times $2^{N/2-1}$, which the code subtracts.

**Three things that cost us runs.** Evaluate the second field at $y^0$, not at the newly displaced coordinates: the cascade diverged (F-106). Refit all node coefficients together, because copied single values lost heavily (F-128, F-105, F-104). Never copy the vector between 2D and 3D (F-129). Interpolating it linearly in $r_s$ between fitted 3D cells did work (E-110). For the charge wave, $h=0.01$ was a fair start on small cells and too large at 114 electrons (E-124, E-024).

A nonzero slope of the backflow at contact changes the same-spin cusp. These new fields are odd and smooth, so they add none. The original polynomial backflow does, see [pair-cusp-with-backflow](pair-cusp-with-backflow.md).

**In the code:** [nodes/state.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/nodes/state.py#L38-L78), charge and spin wave displacement and dressed orbitals [modes/state.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/modes/state.py).
