---
title: Endpoint response of a Gaussian pair-sum displacement field
origin: ours
source:
models: HEG2D
status: derived
checked_how: Muse, 2026-12-23: derived Jacobian split, exact N=2 (+1) and uniform-mode (-1) cases, synthetic aggregate test N=26/74 (O-30)
code:
experiments: O-30
carries_to: HEG3D
carry_tried: no
added: 2026-12-23, Muse
---

For $g_i=-c\sum_j e^{-a|d_{ij}|^2}d_{ij}$, $d_{ij}=x_i-x_j$, a displacement pattern $u$ gives

$$
\delta g_i=\sum_j K_{ij}(u_i-u_j),\quad K_{ij}=-e^{-a|d|^2}(I-2a\,dd^T),
$$

split into explicit $(\sum_jK_{ij})u_i$ (sources fixed) and endpoint $-\sum_jK_{ij}u_j$ (sources move).

**Symbols:** $x$ fractional coordinates, $a=4\pi^2b$ for width $b$, $c$ an overall scale that cancels in ratios.

**Holds when:** minimum-image separations, away from image boundaries. There is no universal endpoint/explicit ratio: $+1$ for a pair with $u=g$, $-1$ for uniform $u$, and synthetic $u=g$ tests give norm ratios 1.2-3.3 with an ill-conditioned, sign-flipping projection ratio. A generic $0.5\times$ endpoint term therefore does not explain the 28.37 vs 18.97 time ratio (see imaginary-time-local-flow).

**In the code:** branch o30-endpoint-response-muse at bf303a7d0eaaaf42704af545c993a27400928f84, research/o30-endpoint-response/endpoint.py (own implementation).

**Other problems** (our inference, not tested): same split applies to any pair-sum backflow field in 3D.
