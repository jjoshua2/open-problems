---
title: Covariance of a direct energy with a signed gain on overlapping chains
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-27. Exact cancellation and chain-order controls, then reapply each contrast directly to chain deletions and compare errors.
code: matched-bridge-deletions
experiments:
experiment_log: X-heg-cross-motion
carries_to: HEG3D, Hubbard, tJ
carry_tried: no
added: 2026-12-27, Codex
---

A change in trial state may be cheap to estimate even when its absolute energy is noisy. Let X and A be direct energies on independent sets of chains. Let g estimate X minus A by a [bridge](three-state-signed-bridge.md) using a subsample of **both**. The weighted energy $D_\lambda=\lambda(X-g)+(1-\lambda)A$ and consistency contrast $R=X-g-A$ share the two sources. A positive g favors A. Use the same units throughout.

For a deletion of chain j in stratum s (either X or A), form $v_{sj}=(X,A,g)$ with that chain removed everywhere. Leave the other source intact. Resolve the bridge equation on its reduced samples with the original stratum masses. With $m_s$ independent chains in stratum s and $\bar v_s$ the mean over deletions, use

$$
V=\sum_s\frac{m_s-1}{m_s}\sum_j(v_{sj}-\bar v_s)(v_{sj}-\bar v_s)^\top,\qquad
\operatorname{SE}(D_\lambda)=\sqrt{c^\top V c},\quad c=(\lambda,1-\lambda,-\lambda).
$$

For R, use $(1,-1,-1)$. The direct terms have zero cross covariance. Retain both cross terms with g. See also [stratified signed errors](stratified-signed-chain-errors.md). Conditional on fixed trials and weights, this requires an equilibrated sampler, matching chain order, stable signed denominators and adequate independent starts. If g were exactly X minus A, R would have zero jackknife error and D would have A's error. Pairing g with the wrong deletions destroys that cancellation even though every marginal error stays fixed.

[Python implementation](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/samechains.py) and [study](../../log/2026-12-27-X-heg-cross-motion-Codex.md). In other models the same calculation could audit two importance-sampled observables evaluated on shared chains. Check the action of each deleted chain on the fitted bridge and any signs first.
