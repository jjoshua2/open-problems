---
title: Linear stripe windows and random sampling of component local energies
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/subset.py
licence: unspecified
models: Hubbard
formulas: hubbard-stripe-subset
tests: 7680 conditional numerators, 1920 selected component energies matched the eight-component calculation
experiments: N-04, N-05
added: 2026-12-26, Codex
---

[Sampling and replay](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/SUBSET.md) implement a paired comparison of two linear combinations of signed stripe translates. [The three-position builder](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/pack_windows.py) creates a regular host without sampling inside the amplitude. These are separate tasks. Only the first can use the random subset. [Longer runs](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/LONGER.md) give the results of X-hubbard-combined-edges, following the stripe tests N-04 and N-05. The verifier still uses its own estimator.
