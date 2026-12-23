---
title: Small solvers for amplitude and node parameters
kind: optimizer
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/unified/projection.py
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: amplitude-step-and-block-solve, projected-three-body-start, reweighted-energy-identity
tests: algebra checked on toys (Claude 2026-12-23); held-out chains in every experiment listed
experiments: V-084, V-083, E-152, E-157, V-105, E-149, F-140
added: 2026-12-23, Claude
---

**What it does:**

- one linear solve that projects all old amplitude layers and the energy gradient into one new field: [unified/projection.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/unified/projection.py#L26-L52)
- exact path minimum and Ritz step for one coefficient with all others following: [lowq/coeff.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/coeff.py#L14-L50)
- joint or alternating node and amplitude steps: [joint/coupled.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/joint/coupled.py#L12-L56), [cycles/iterate.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/cycles/iterate.py), [response/alternate.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/response/alternate.py)
- direct solve with capped coupling: [melt/solve.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/melt/solve.py)

**How to use it:** fit on half of the chains, score on the other half, then sample the new state. Reuse the ridge values as a start: 1e-5 for the big projection, 0.012 for the amplitude layers.

**Limits:** research scripts that expect their own sample banks. The projection assumes the old state is already good. A step that looks good on the training model can lose on fresh chains (E-152).
