---
title: Real plane-wave fluid determinant and signed spin verifier
kind: wavefunction
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/gasbuild.py
licence: Apache-2.0
models: HEG2D
formulas: nested-inversion-pairs
tests: Codex Q-06, 2026-12-23. Nine parent spot checks in day/data/gasChecks.json across 64/10 and 128/10,11. Free kinetic discrepancy below 2e-11 microhartree per electron, largest correlated spin-raising residual below 1.3e-13.
experiments: Q-06
added: 2026-12-23, Codex
---

## What it does

[gasbuild.py](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/gasbuild.py#L7-L43) specializes the periodic native evaluator for a real determinant of [nested inversion pairs](../formulas/nested-inversion-pairs.md). Each contiguous pair of columns uses one wavevector. The first `p[99]` rows and columns are the majority block, the rest the minority block, with zero cross-block entries. The implementation supplies orbital values, gradients and the second derivative contracted with the backflow metric. Both spin counts must be even. The scalar correlations and backflow must remain spin blind.

## How to use it

The source is on `codex/heg-q06` at `9402be1c96c87d7f1dedfee45be4d01548e8fb97`. In an isolated checkout start in `research/heg-periodic-fields/` with g++, OpenMP, OpenBLAS, Python, NumPy and SciPy. The build also supplies the scalar-only evaluator used by the checks.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE CUDA_VISIBLE_DEVICES=''
nice -n 15 bash day/replay.sh build
source day/env.sh
research_cpu day/scalar.py
research_cpu day/gasbuild.py
research_cpu day/gascheck.py
```

[gascheck.py](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/gascheck.py#L10-L107) writes `day/data/gasChecks.json` for saturated, balanced and half-polarized fluids at $r_s=32$. It tests signed row regrouping with the map on. With displacements disabled, it subtracts the scalar envelope and compares independent NumPy determinants and the free kinetic energy $2K\sum_g |k_g|^2$, where each occupied pair enters once per spin and $K=10^6/(2Nr_s^2)$ gives µHa per electron. The correlated kinetic trace is checked by differencing native gradients. The verifier also checks the potential against a separate Ewald sum.

## Limits

Each parent check uses one configuration and both wrap directions. The free trace uses the supplied occupied list, so it cannot catch a wrong shell shared by both paths. Validate both cell directions and enumerate the full signed reciprocal grid when adapting to another cell. The builder uses exact source replacements tied to the pinned native code. This pin includes the twist metadata fix needed for the liquid training pipeline.
