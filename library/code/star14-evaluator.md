---
title: Star14 signed evaluator and independent NumPy reference table
kind: wavefunction
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/state14.py
licence: Apache-2.0
models: HEG3D
formulas: star14-image-reduction, neighbor-star-contractions, bounded-log-gates, moved-node-backflow-and-pairing, dressed-orbitals-and-shell-flow-3d, density-triangles
tests: On 60 rows including 28 negative amplitudes, maximum absolute log magnitude error 5.33e-14 and zero wrapped phase error comparing the NumPy paths in X-heg14-star-pair
experiments:
experiment_log: X-heg14-star-pair
added: 2026-12-27, Codex
---

**What it does**

Evaluates the frozen [Star14 checkpoint](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/shells/star14_30.npz) at Γ on the 14-electron simple cubic cell, $r_s=30$ bohr. SHA-256 `0777049c362fc3a17d795402c34f347e6fba4c6be3f38002aa9a1ff466db1fa0`. The [portable evaluator](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/state14.py#L170-L249) adapts [shells/state3.py](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/shells/state3.py) with [reduced image sums and shared charge moments](../formulas/star14-image-reduction.md). It keeps all 248 stored numbers. The extra shell-flow coefficients vanish here. The quadrupolar motion and the changed `node` vector distinguish the determinant from #52. See [star contractions](star-contractions.md) for the generic scalar kernel.

The [independent reference](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/reference14.py#L130-L248) builds the geminal with complex waves of both signs and sums 27 periodic images per particle before excluding repeated neighbor labels. It includes the same fixed $-6\log 2$ normalization. Comparison calls the selected evaluator only after forming the reference amplitudes.

**How to use it**

From `research/heg-periodic-fields/` on `codex/heg-cross-motion` at `2eb75583d20239cc8556329c6b9fc2a7f81719ea`, choose fresh output paths. The reference and comparison below require NumPy only.

~~~bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 18 python3 starpair/reference14.py \
  --seed 147730 --params shells/star14_30.npz \
  --configs work/starpair/repeat14.npz --report work/starpair/repeat14.json \
  --compare starpair/state14.py
~~~

For one flattened float64 row of 42 Cartesian coordinates in bohr, seven up then seven down, call `make(instance, np)(params, row)` with a dictionary of checkpoint arrays. For batched JAX with x64 enabled, call `build(instance)(params, rows)`. Both return sign and log magnitude. The reference NPZ fields are `x` and complex `logpsi`, with phase 0 or $\pi$. Use the [instance file](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/data/sc_14_P_7_7_30.json) and [table instructions](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/reference14.md).

**Limits**

The [fixed-point checks](../../log/2026-12-27-X-heg14-star-pair-Codex.md) include same-spin swaps, spin-block exchange, wraps, common shifts, cubic symmetry and 32 compression probes. The 60 rows derive from four uniform base configurations. Equilibration, statistical compression tests and energies require separate samples. Balanced spin counts by themselves do not certify a singlet. For the local research comparison see [the paired sampler](star14-paired.md).
