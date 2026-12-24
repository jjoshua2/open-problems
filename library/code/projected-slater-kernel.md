---
title: Collinear singlet Slater kernel and full spin-space verifier
kind: kernel
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/kernel.cpp
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: collinear-singlet-pencil, singlet-pencil-woodbury
tests: Full eight-electron spin projection, BCC54 crossings and finite differences in release/data/checks.json, direct versus reduced drift in day/data/planeChecks.json
experiments: Q-06
added: 2026-12-23, Codex
---

**What it does**

On branch codex/heg-q06 the [direct implementation](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/kernel.cpp#L13-L78) factors the entire real determinant pencil at each Gauss–Legendre point. It rescales the signed terms by the largest log magnitude before summing. The cancellation diagnostic is the magnitude of the signed sum divided by the sum of magnitudes. A failed projected quadrature [retries at one higher order](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/kernel.cpp#L159-L167), then signals failure through a nonfinite diagnostic. The [optional 2D drift](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/reduce.h#L19-L62) uses smaller matrices and retains the direct path for full traces.

**How to use it**

From research/heg-periodic-fields in an isolated checkout of the linked commit, run the following CPU checks. The scripts write results under release/data and day/data. The banks stage regenerates large inputs and can be skipped if the required banks already exist.

~~~bash
export CUDA_VISIBLE_DEVICES='' OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
nice -n 15 bash release/replay.sh checks
nice -n 15 bash day/replay.sh build
nice -n 15 bash day/replay.sh banks
source day/env.sh
research_cpu day/test_plane.py
~~~

Pass float64 batches of shape (batch, electrons, dimension), up rows first, in units of \(r_s\) bohr to [State.ev](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/run.py#L85-L112). Mode 0 returns the log magnitude, sign, cancellation diagnostic and gradient in columns 0, 1, 3 and 5 onward. Mode 2 also fills column 2 with the log Laplacian and column 4 with the potential in µHa/e. For [Plane](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/plane.py#L23-L46), the 128 twist flag 0 selects 10 and 1 selects 11. Set fast=False to use the direct reference.

**Limits**

The [full spin-space oracle](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/check.py#L30-L60) enumerates all 70 balanced spin strings for eight electrons. Its [saved agreement](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/data/checks.json) checks the parity convention and common scalar and backflow. Larger cells use sampled tests. The [2D drift comparisons](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/planeChecks.json) cover 112 configurations per cell and twist, with minimum cancellation above 0.04. More severe cancellations need direct checks. A pinned kernel call supplies no translation projection on its own.
