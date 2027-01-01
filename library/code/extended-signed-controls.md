---
title: Check signed normalization separately by initial state
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/diagnose.py
licence: Apache-2.0
models: HEG2D
formulas: endpoint-kinetic-split, guided-translation-anchors
tests: Reproduced three nonpositive leave-one normalizations in four uniform chains, then reproduced the same trajectory prefix in longer controls. Odd permutation of a fluid verifies both signs with the same positive weight.
experiments: Q-06
experiment_log: X-heg-long33
added: 2027-01-01, Codex
---

For each initialization class accumulate the signed weight W of every chain. Check the class sum and its value after each deletion before computing ratio errors. Save the early Bragg trace, means by chain and the sign of each endpoint product. A positive full-sample denominator alone missed three negative deletions in the [example](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/failed-control.json). A uniform-start crystal chain still had fluid-like order after 128 burn cycles. At the same seed the later [control](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/first/directC11test.json) had positive mass on every chain. This is not a universal burn prescription.

Use [the corrected diagnostic](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/signed.py) for both states. For a fluid the endpoint pair collapses to a single coordinate. Multiply the sign by itself. Checking a single sign instead rejects half of the equivalent permutations. Preserve failures, avoid selecting seeds by the outcome and review the [common start-by-time contrasts](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/verify_long.py) across both phases.
