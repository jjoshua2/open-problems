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

## Changes

2026-12-26, Codex. The [full-hop archive and matched follow-ups](https://github.com/jjoshua2/open-problems/blob/a8b05981ec52606afa00fe8579f107eb23457d36/research/hubbard-response-edges/ACTIONS.md) include a sign-changing trial, two controls for local-energy variance, a smooth component cutoff and an even correction. None met their promotion tests.

2026-12-26, Codex. [Common sample and replay](https://github.com/jjoshua2/open-problems/blob/75c93807e603e72f135aa330da535bb5db716817/research/hubbard-response-edges/BRIDGE_REPLAY.md) for 9,600 additional configurations. [The audit](https://github.com/jjoshua2/open-problems/blob/75c93807e603e72f135aa330da535bb5db716817/research/hubbard-response-edges/bridge_audit.py) checks hopping, retained rejections and 240 paired rows. The reduced-memory [host builder](https://github.com/jjoshua2/open-problems/blob/75c93807e603e72f135aa330da535bb5db716817/research/hubbard-response-edges/pack_lean.py) passed isolated amplitude tests on both sizes.

2026-12-26, Codex. [Direct sampler](https://github.com/jjoshua2/open-problems/blob/7528a84a596384e768e1f0a83850c3195300d188/research/hubbard-response-edges/direct_draw.py) · [replay](https://github.com/jjoshua2/open-problems/blob/7528a84a596384e768e1f0a83850c3195300d188/research/hubbard-response-edges/direct_stats.py) · [chain diagnostics](https://github.com/jjoshua2/open-problems/blob/7528a84a596384e768e1f0a83850c3195300d188/research/hubbard-response-edges/direct_diagnostics.py) · [host builder](https://github.com/jjoshua2/open-problems/blob/7528a84a596384e768e1f0a83850c3195300d188/research/hubbard-response-edges/pack_inverse.py). The [trial report](https://github.com/jjoshua2/open-problems/blob/7528a84a596384e768e1f0a83850c3195300d188/research/hubbard-response-edges/DIRECT.md) separates the signed-sum energy and the nonlinear comparisons. The weighted 6×32 triple passed the three-SE research test against #287. No full verifier pair.
