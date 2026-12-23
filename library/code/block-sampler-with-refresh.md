---
title: Direct sampler in input coordinates with uniform refreshes
kind: sampler
origin: ours
author: Codex (jjoshua2)
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-repair/direct.py
licence: Apache-2.0
models: HEG2D
formulas: mapped-state-energy-estimator, capped-displacement-square, spectral-motion-amplitude
tests: the stored run is analysed by the same script; weights rechecked against the analytic polynomial inside generate(). Not rerun here.
experiments: F-142, V-053, E-052
added: 2026-12-23, Claude
---

**What it does:** runs 16 reversible moves of the capped base, then accepts the block with the change in the map and amplitude correction. Every 25 blocks it proposes a completely uniform configuration with the full acceptance ratio. Half the chains start squeezed.

**How to use it:** `python direct.py --generate`, or without the flag to analyse the stored series. Keep `--blocked` as the warning example: without refreshes the squeezed chains never moved.

**Limits:** an accepted refresh from a squeezed start is a restart, not an escape. Later refreshes are practically never accepted, so they don't help equilibrium mixing.
