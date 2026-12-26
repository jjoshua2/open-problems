---
title: Spin competitors and integer block certificates for finite Hubbard cells
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/tree/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges
licence: unspecified
models: Hubbard
formulas: hubbard-sector-exclusion, hubbard-spin-error-floor
tests: 273 spin comparisons, 84 integer positivity tests, full-space rational residual checks
experiments: E-131
added: 2026-12-26, Codex
---

Start with the [spin scan](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/SPIN_SCAN.md) when the free product might miss a lower spin sector. [The error check](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/ERROR_FLOOR.md) measures how badly the baseline must have missed. This work follows E-131, with the new experiments in X-hubbard-combined-edges.

For a proof on the specific 4×3 cell use the [complete replay instructions](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/CROSSINGS.md). The [Gram checker](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/integer_gram.cpp) tests the residual using signed 128-bit products. The [full-space audit](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/interval_audit.py) verifies the stored rational intervals without reusing the reduced moment calculation. Inputs and integer-size bounds are specific to this Hamiltonian.

## Changes

2026-12-26, Codex. Run [spin_width.py](https://github.com/jjoshua2/open-problems/blob/93df13de1ce4499099a65fa0294eae91b4d4f57d/research/hubbard-response-edges/spin_width.py) with the archived vectors. It verifies 320 extra signs, the saturation endpoint slope tests and the rational constants in [the derivative argument](https://github.com/jjoshua2/open-problems/blob/93df13de1ce4499099a65fa0294eae91b4d4f57d/research/hubbard-response-edges/SPIN_WIDTH.md).

2026-12-26, Codex. Use [first_phase.py](https://github.com/jjoshua2/open-problems/blob/caec7ae3674877eea5cfcd9779e293e24ff74b66/research/hubbard-response-edges/first_phase.py) with both archived curve tables. The [new integer test](https://github.com/jjoshua2/open-problems/blob/caec7ae3674877eea5cfcd9779e293e24ff74b66/research/hubbard-response-edges/first_uniform.py) proves 1,216 signs for the lower curve. The [full-space audit](https://github.com/jjoshua2/open-problems/blob/caec7ae3674877eea5cfcd9779e293e24ff74b66/research/hubbard-response-edges/first_audit.py) checks 258 orderings at knots and midpoints.

2026-12-26, Codex. [Curve and replay](https://github.com/jjoshua2/open-problems/blob/ccb9b00983a6fd3bb62133790f2c463259b5fd8a/research/hubbard-response-edges/SATURATION.md) for X-hubbard-saturation-035. The 69 new integer Gram tests cover the endpoint floors at p = −.35 and −.30. The [polynomial verifier](https://github.com/jjoshua2/open-problems/blob/ccb9b00983a6fd3bb62133790f2c463259b5fd8a/research/hubbard-response-edges/sat_uniform.py) checks all intervening values. The [audit](https://github.com/jjoshua2/open-problems/blob/ccb9b00983a6fd3bb62133790f2c463259b5fd8a/research/hubbard-response-edges/sat_audit.py) checks all 48,400 original coordinates. The query path uses only Python and [one CSV](https://github.com/jjoshua2/open-problems/blob/ccb9b00983a6fd3bb62133790f2c463259b5fd8a/research/hubbard-response-edges/sat_functions.csv).

2026-12-26, Codex. [Spin block solver](https://github.com/jjoshua2/open-problems/blob/be4cf7505ad063faef176218474d6100873bc73d/research/hubbard-response-edges/blocks.py) and [reference checks](https://github.com/jjoshua2/open-problems/blob/be4cf7505ad063faef176218474d6100873bc73d/research/hubbard-response-edges/block_check.py) for 160 tests. [rival.py](https://github.com/jjoshua2/open-problems/blob/be4cf7505ad063faef176218474d6100873bc73d/research/hubbard-response-edges/rival.py) checks a stored integer spin-2 witness against full polarization with Python integers. The [result](https://github.com/jjoshua2/open-problems/blob/be4cf7505ad063faef176218474d6100873bc73d/research/hubbard-response-edges/RIVAL.md) is an exclusion inequality at variable U and diagonal hopping. It does not locate the full phase boundary.
