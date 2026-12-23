---
title: patunz train.py: train and measure the base electron-gas state on one GPU
kind: optimizer
origin: other
author: patunz (GitHub account)
link: https://github.com/patunz/qmbl-heg2d/blob/7ea9812f993ef36a26f9329a588ad6525f91a86e/train.py
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: sjb-base-state, stochastic-reconfiguration-step
tests: read line by line by Claude 2026-12-23, not run here. The checkpoints next to it load and evaluate correctly in our copies
experiments:
added: 2026-12-23, Claude
---

**What it does:** stochastic reconfiguration for all 36 numbers with 4096 chains, 20 all-electron moves per iteration, rate 0.05, relative diagonal shift $10^{-3}$, largest step 0.1 in the metric, 1500 iterations. Then it measures and writes parameters, history and energy. Local energies come from the verifier's own functions, so training and scoring agree.

**How to use it:** `python train.py --instance-file I.json --verifier PATH --out DIR`, with `--init params.npz` to start from another state. States and checkpoints are described in [patunz-qmbl-heg2d](patunz-qmbl-heg2d.md).

**Limits:** `--verifier` must be a checkout of the official verifier. The defaults assume a GPU. On a CPU use [the numba trainer](extended-sjb-numba-trainer.md) for 2D. The step size of an all-electron move shrinks with $N$, so large cells mix slowly. We found no published trainer for our own 3D cells of 66 to 226 electrons.
