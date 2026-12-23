---
title: Probe noise of the flow determinant grows linearly in N at fixed step strength
origin: ours
source: finkenrath-2013, hasenbusch-2018
models: HEG2D
status: derived
checked_how: Muse, 2026-12-23: expansion re-derived; synthetic translation-invariant Jacobians N=50-400, determinant identity to 6e-13, probe mean and sd matched exact formula (O-46)
code: flow-volume-estimator
experiments: E-166, O-46
carries_to: HEG3D
carry_tried: no
added: 2026-12-23, Muse
---

For the one-probe estimate $R$ of $\det T$ on
[flow-volume-local-blocks](flow-volume-local-blocks.md), with eigenvalues
$t_j$ of $T$ and $c_j=t_je^{1-t_j}$,

$$
\log\frac{\mathbb E R^2}{(\mathbb E R)^2}
=-\frac12\sum_j\log\left[1-(1-c_j^2)^2\right]
=\frac12\sum_j(t_j-1)^4+O\!\left(\sum_j|t_j-1|^5\right).
$$

**Symbols:** $T$ is the block-preconditioned step Jacobian there;
the relative sd of one probe is $\sqrt{\exp(\text{log-noise})-1}$.

**Scaling (O-46, synthetic):** at fixed step strength and fixed physical
range, $\sum_j(t_j-1)^4/N$ and log-noise per particle are ~constant in
$N$ (50 to 400, ~20% rise), so total log-noise grows linearly in $N$
and relative sd as $\sqrt{e^{N\ell}-1}$. A per-particle bound is not a
uniform total-noise bound. At E-166 noise levels
($\ell\sim2$--$4\times10^{-8}$ per step) the extrapolated 8-step sd at
$N=400$ is still ~0.3-0.4%; at 5x that step strength it is ~6.5% per
step at $N=400$. CG iterations to solve $Tx=z$ were 5-15 and Taylor
terms for $e^{T-I}$ 6-14, ~flat in $N$, growing with strength.
Probe vs dense slogdet timing crossover was near $N\sim100$--200 in an
unoptimized Python/sparse implementation (dense 0.29/2.1/17/121 ms at
$N=50/100/200/400$).

**Holds when:** same conditions as flow-volume-local-blocks; the
$N$-scaling numbers are synthetic Jacobians calibrated to E-166 by
noise level, not saved configurations of a real state.

**In the code:** [O-46 scan](https://github.com/jjoshua2/open-problems/blob/cac19b6067b299f450b03bdff2d5726969e56ab2/research/o46-flow-volume/scan.py) at `cac19b6`.

**Other problems** (our inference, not tested): in 3D replace $2N$ by
$3N$; $\ell$ per particle must be remeasured, the linear-in-$N$ form
should carry over.
