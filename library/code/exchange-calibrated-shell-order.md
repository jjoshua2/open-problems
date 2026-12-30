---
title: Square-shell angular and density comparison with finite exchange
kind: observable
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/order21.py
licence: Apache-2.0
models: HEG2D
formulas: free-factorial-shell-density, square-disjoint-angular-filter
tests: Exact 13-site quadrature and 21-particle edge enumeration, D4 checks and bridge normalization
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

Uses 18 directions in squared shells 17, 20, 25 and 26 with equal weight per shell. Separates axial and oblique 25. The two-stage test checks the free reference before loading held-out banks. Coordinates must be in units of $r_s$. The connected moment is specific to square symmetry and uses every ordered disjoint quadruple. The [control card](https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/data/orderCheck.json) gives projection coefficients, direction labels and the full free exchange matrix.
