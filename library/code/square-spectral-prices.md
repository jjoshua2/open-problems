---
title: Finite changes from HEG verifier density probes
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/triples.py
licence: Apache-2.0
models: HEG2D
formulas: distinct-triple-trace, density-triangles, moment-saving-forecast
tests: Matched all five HEG diagnostic triangles within 3e-15, checked coordinate derivatives, evaluated on disjoint trajectories
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

Compare [the fixed basis](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/triples.py) to the HEG square residuals in research-stable 2.6.2. Group triangles by determinant and side lengths, allowing tied square point group orbits. Use two training samples for the force, separate gradient samples for the metric and two untouched sets for finite steps. The [small gains](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/data/triadscores.json) are estimates on parent draws. The diagnostic itself measures no energy gain.
