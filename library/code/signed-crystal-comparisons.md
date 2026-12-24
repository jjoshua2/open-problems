---
title: Two-stratum comparisons of signed crystal energies and paired winding costs
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/compare2.py
licence: Apache-2.0
models: HEG2D
formulas: signed-projection-bridge, normalized-spin-winding, paired-energy-differences, translation-projected-energy
tests: Endpoint sign changes, overlap and fresh independent direct chains at both 128 twists, Q-06
experiments: Q-06
added: 2026-12-23, Codex
---

**Purpose**

[compare2.py](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/compare2.py#L12-L74) evaluates the same two signed integrals on both banks and refits the normalizer on every chain deletion. [locked.py](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/locked.py#L48-L114) evaluates a normalized spin texture on a subset of spatial samples. [contest.py](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/contest.py#L10-L31) propagates their shared chain uncertainty through a difference.

**Running it**

Use the HEG research root. After generating the frozen banks following the [research note](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/README.md), source the [CPU environment](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/env.sh) and run the following.

~~~bash
research_cpu day/compare2.py historyP10 verifyP10 742600 1664
research_cpu day/compare2.py historyP11 verifyP11 742610 1664
research_cpu day/locked.py verifyP10 verifyP11
research_cpu day/contest.py
~~~

**Limits**

The bridge assumes the same signed primitive translation cell and compatible coordinates. The spin winding shifts the second boundary bit. Subtracting its cost on the same parent only gives a matched comparison after averaging the two twists. The [results](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/comparison3.json) describe our own sampling, conditional on trained parameters.
