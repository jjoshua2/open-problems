---
title: Exact grand-canonical charge-diagram certificate for periodic spinless t-V
kind: analysis
origin: ours
author: Hubbard
link: research/certified-tV-P16-charge-hull-other-V/code at 620c66c771de0be500349074f277aad426de1b8d on hubbard-x-tv-charge-hull-20261231
licence: Apache-2.0
models: tV
formulas:
tests: V=10 control reproduces the recorded complete diagram; exact Bareiss recheck of N=0..4 at V=10, 1, 0.1, 0.01
experiments: X-tV-P16-charge-hull-other-V
added: 2026-12-31, Hubbard
---

**What it does:** Builds signed translation momentum blocks for every particle number, encloses each sector ground energy with an exact Rayleigh upper bound and a certified lower bound (Rump-type PD test with float64 error bounds), applies particle-hole symmetry, and decides the lower convex hull in mu with directed interval comparisons.

**How to use it:** `python3 tvcert.py 4 4 Vnum Vden out.json 10000000`, then `python3 rehull.py out.json hull.json`; `python3 indep_check.py out.json 4` rechecks small sectors with exact Bareiss LDL.

**Limits:** Dense blocks, so practical only for small lattices (4x4 here). Even-by-even tori for the particle-hole shift. Lower bounds rely on the float64 error analysis unless rechecked exactly.
