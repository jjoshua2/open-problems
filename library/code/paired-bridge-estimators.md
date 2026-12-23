---
title: Two-bank bridge between trial states
kind: analysis
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/joint/bridge2.py
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: paired-energy-differences, reweighted-energy-identity
tests: formulas exact on a 1D toy with different nodes (Claude 2026-12-23)
experiments: E-005, E-152, E-153, V-105
added: 2026-12-23, Claude
---

**What it does:** energy difference, overlap and mixtures of two states from samples of both, with the normalization solved again in every leave-one-chain-out copy. Version for samples from a guide, with separate error strata: [winding/bridge_r.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/bridge_r.py#L4-L28). One-bank ratio estimates: [theory.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/theory.py#L81-L86).

**How to use it:** `combine(banks)` takes, per bank, log ratio, relative sign, and both local energies, shaped chains by samples.

**Limits:** needs both local energies on both banks. Equal weight per bank, whatever its length. It can't rescue two states with tiny overlap (F-120).
