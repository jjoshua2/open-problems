---
title: Translation-averaged spatial-block asinh gate
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: synthetic extensive-correction test by Muse, 2026-12-23 (seed 20261223, 4000 configs, N=26..416); no HEG energy computed
code:
experiments: O-36, F-117, V-002, V-091
carries_to: Hubbard, tJ
carry_tried: no
added: 2026-12-23, Muse
---

$$
G_{\mathrm{block}} = \mathbb{E}_o\left[\sum_b s_b\,\mathrm{asinh}\left(v_b(o)/s_b\right)\right],
\qquad v_b(o)=\sum_{i\in b(o)} f_i,\qquad s_b=\alpha\sqrt{n_0}\,\sigma_f
$$

**Symbols:** the raw log-amplitude correction decomposes per electron, $v=\sum_i f_i$ with typical size $\sigma_f$; the cell is tiled by blocks $b$ of fixed physical size holding $n_0$ electrons on average, so the block count grows with $N$; $o$ is the grid origin, averaged over; $\alpha$ sets the gate strength. Slope is 1 at the origin: $G=v-\mathbb{E}_o\sum_b v_b^3/(6s_b^2)+\dots$

**Holds when:** you want the tail protection of a global asinh gate without its size inconsistency. A continuous global gate that is exactly additive over independent subsystems must be linear, so the global gate necessarily couples distant regions. Here subsystems separated by more than a block diagonal never share a block for any origin: additivity and zero gate-induced distant coupling are exact, origin averaging gives translation invariance, and $\exp(G)$ is positive so nodes are unchanged. In the synthetic test the signal preservation (variance ratio 0.376-0.379, regression slope 0.610-0.615 at $\alpha=0.5$, $n_0=13$) was independent of $N$ from 26 to 416, while a fixed-scale global gate decayed (0.565/0.743 to 0.170/0.395). A localized clump of 13 electrons at $f=3$ gave 6.79, against 12.48 global and 16.20 per-electron (raw 39).

**Watch out for:** a uniform clump response is extensive (77.1 at $N=208$, $f=1$, against 19.7 global and 150.1 per-electron) - that is what additivity requires, and the global gate's subextensive bound is its inconsistency. The per-electron endpoint already lost energy (F-117); this intermediate form has no energy measurement yet. Cusp slopes are scaled by the local gate derivative, as with the global gate, and must be checked. Cost is origins times blocks per evaluation.

**In the code:** [research/o36-block-gate/block_gate.py](https://github.com/jjoshua2/open-problems/blob/f398312d95c568c90648f6ddf51805e5926ee77c/research/o36-block-gate/block_gate.py) at `f398312`, results in the same folder. Compare [bounded-log-gates](bounded-log-gates.md).

**Other problems** (our inference, not tested): on Hubbard or t-J, a correction that decomposes per site could be gated over fixed-size spatial blocks averaged over lattice translations, keeping exact additivity over separated regions where a global gate would couple them. What would have to change: the per-site decomposition and the block size in lattice units.
