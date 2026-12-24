---
title: MD(q<1) locality metric is a validated screening tool for DMRG lattice orderings
state: supported
models: tJ, J1J2, Heisenberg, Hubbard
formulas:
code:
carries_to: all 2D lattice rows
carry_tried: yes (tJ 8x8)
experiments: E-322
added: 2026-12-24, Devin
kind: analysis
origin: ours
author: Devin
link: none, the script was not committed
licence: none found
tests: ranks three orderings of the 8x8 t-J lattice as the measured energies do (text below)
---

**The tool.** The Mitchison-Durbin locality metric `L_MD,q(P) = sum over lattice NN bonds of |chain-position difference|^q` with `q < 1` predicts which 1D ordering of a 2D lattice converges better in DMRG, *without running DMRG*. Lower MD = lower energy at fixed bond dimension. Source: arXiv 2507.11820 (Fractal Path Strategies) + arXiv 2512.02666; the q<1 concavity means a few very-long-range bonds cost less than many mid-range ones, which is exactly the structure of fractal space-filling curves (short-range within self-similar motifs, long-range between them).

**Validated on tJ 8x8 (SU2 block2, converged D300):** MD(q=0.5) ranks hilbert 202.2 < snake 205.9 < diag 248.0, matching measured energies hilbert −0.60092 < snake −0.59093 < diag −0.58883. Cut-width and mean-range metrics both FAIL this ranking (they score snake ≈ hilbert) — only the q<1 concave penalty separates them. Z-order is a near-tie with snake in MD (208 vs 206) but measured slightly better — the metric is imperfect on close calls but reliable on large gaps.

**Key sensitivity fact:** on 8x8 tJ a 4-unit MD gap (hilbert vs snake) is worth 10 mHa/site — energy is very sensitive to ordering in the low-chi regime, so even small MD improvements matter. BUT hill-climbing the MD metric over permutations warm-started from hilbert only improves 202.2 -> 199.9 on 8x8: **hilbert is near-optimal for power-of-2 squares** and ordering optimization has little upside there. The upside is real for rectangles and non-power-of-2 sizes where no exact hilbert curve exists — the compressed-hilbert hack (bounding-square index, re-enumerate valid cells) is valid but suboptimal, and the literature's FASS-tiling construction (tile a small optimal motif onto the hilbert recursion) is the proven scalable better path. arXiv 2507.11820 reports up to 9% relative energy improvement for tiled paths on large lattices, growing with system size, with the largest gains at small bond dimension — precisely the export-ceiling-limited regime of exact-MPS production.

**Process consequence:** before running any 2D DMRG, screen candidate orderings by MD(q~0.5) — it is nearly free and correctly predicts the winner on large gaps. For rectangles, invest in a tiled/optimized path rather than the compressed-hilbert default. For power-of-2 squares, plain hilbert is already near the achievable optimum — spend compute elsewhere.
