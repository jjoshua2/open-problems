---
title: Recover joint energy errors from direct chain sums and bridge deletions
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/samechains.py
licence: Apache-2.0
models: HEG2D
formulas: direct-bridge-covariance, stratified-signed-chain-errors, three-state-signed-bridge
tests: Synthetic exact cancellation with a chain-order counterexample, original HMC summary, MALA marginals, covariance matrix versus direct contrast jackknives.
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

**What it does**

On the polarized 128/31 cell, [samechains.py](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/samechains.py) pairs full direct chain sums with the [signed bridge](cross-three-state-bridge.md) after matching chain digests and order. It checks HMC and Langevin independently. [Derivation](../formulas/direct-bridge-covariance.md).

**How to use it**

From the pinned research/heg-periodic-fields tree run `nice -n 19 python3 -BS motion/samechains.py --check`. Standard Python 3.10, no banks. The [results](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/data/samechains.json) keep both twists, ordinary and bounded shifts, 3×3 covariance matrices and the envelope from separate maximum block errors. For a new replay keep assertions on and omit the flag.

**Limits**

Using the 12 held-out job pairs, direct Flex gave a fluid minus crystal gap of −.244 ± .257 µHa/e. Combining the corrected Cross and direct estimates in proportion to draws gave −.383 ± .105 with an envelope of .120. The HMC outcomes were known before choosing the count weights. The residual is an internal consistency check and can miss a common error in every energy. Selection, unseen tails and fitting uncertainty are outside the conditional standard errors. See [research note](https://github.com/jjoshua2/open-problems/blob/c8b932d92262c04d91c1c047c6580482bd360de4/research/heg-periodic-fields/motion/samechains.md) and [experiment](../../log/2026-12-27-X-heg-cross-motion-Codex.md).
