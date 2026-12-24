---
title: Triangular density products, elastic fields and scalar response fitting
kind: kernel
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/fourier.cpp
licence: Apache-2.0
models: HEG2D
formulas: crystal-density-mesh, bragg-displacement-fields, anchored-density-response, reweighted-energy-identity
tests: Against direct Fourier products, finite differences, translations and an analytic transverse perturbation on both sizes in Q-06
experiments: Q-06
added: 2026-12-23, Codex
---

**Purpose**

[The quadratic and cubic kernel](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/fourier.cpp#L9-L76) returns real log-amplitude features, coordinate Laplacians and gradients. Supplying weights computes a single combined feature. [The elastic kernel](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/elastic.cpp) forms quadratic products of charge and first-star sidebands, up to fourth order in density modes. The [kinetic regression](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/joint2.py#L61-L204) includes amplitude and backflow tangents. A separate [density response fit](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/rsfit.py#L54-L140) keeps the nodes fixed.

**Running it**

From the HEG research root, run the build stage in [replay.sh](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/replay.sh), the [kinetic metric build](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/metric.sh) and the [elastic build and tests](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/sound.sh). The latter script also fits responses using previously generated banks. For just the elastic kernel run its compiler line followed by the numerical test in [elastic.py](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/elastic.py#L111-L157). Compare the [charge](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/densityChecks.json) and [elastic](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/elasticChecks.json) checks.

**Limits**

The native arrays assume two dimensions, at most 128 particles, integer reciprocal indices within ±32, and double precision. The score solve is a proposal. A finite step needs a separate evaluation and a change of nodes needs both supports. Fitted coefficients belong to the specified size, mesh and density.
