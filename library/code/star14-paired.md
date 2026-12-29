---
title: Two-sided MALA sampler for Star14 and the frozen 14/30 cycle checkpoint
kind: sampler
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/paired14.py
licence: Apache-2.0
models: HEG3D
formulas: signed-cross-kinetic-control, paired-energy-differences, reweighted-energy-identity, star14-image-reduction
tests: NumPy signs and logs, directional derivatives, two finite-difference kinetic traces, two Ewald splittings, wraps, translations and exchange, then two independent production runs in X-heg14-star-pair
experiments: E-444
experiment_log: X-heg14-star-pair
added: 2026-12-27, Codex
---

**What it does**

Compares [#52's cycle checkpoint](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/modes/cycle-14_30.npz) against [Star14](star14-evaluator.md) on the same cubic 7-up, 7-down Γ cell at $r_s=30$. The [loader](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/paired14.py#L84-L120) asserts the predecessor SHA-256 `daa3b64b55fabe7b3d273a40d4a9e79713ee5de3986d060b5516889e69d88fb5` and records both hashes. Verify the candidate hash against the evaluator page. Both share the base parameters and have different determinants.

The [native kernel](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/paired14.cpp#L79-L128) computes both determinant traces and first derivatives of the new scalar terms. Positions inside this kernel are in $r_s$ units. The [sampler](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/paired14.py#L214-L266) directly targets a mixture of both squared amplitudes. An independent 32-point pilot fixes the log offset. Steps use clipped drift, random scales within ±18% and the full Metropolis reverse correction. Keep the Gaussian displacement unwrapped when evaluating the reverse move. For preexisting banks from two separate densities see [paired bridge estimators](paired-bridge-estimators.md).

**How to use it**

Run in `research/heg-periodic-fields/` on `codex/heg-cross-motion` at `2eb75583d20239cc8556329c6b9fc2a7f81719ea` with NumPy, SciPy and g++ supporting C++17 and OpenMP. Use fresh names. The driver compiles in a temporary directory with assertions enabled in Python.

~~~bash
export CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 OMP_WAIT_POLICY=PASSIVE
nice -n 18 python3 starpair/paired14.py checkRepeat --seed 62401017 --check
nice -n 18 python3 starpair/paired14.py repeatA --seed 62401018 --step .215
nice -n 18 python3 starpair/paired14.py repeatB --seed 62401019 --step .18
~~~

Each production run uses 32 chains, half starting uniformly and half inside a cube of side $0.14L$ for box length $L$. Discard 1,536 transitions and save every fourth for 8,192 draws per chain. Four-thread runs took 441 and 475 seconds with peak process memory below 378,000 KiB each. See [the replay note](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair/paired14.md) for the separate excluded short pilot and raw fields in `work/starpair/NAME.npz`. Summary files go to `starpair/data/NAME.json`. Existing names are refused.

**Limits and diagnostics**

Read `stats.raw`, `stats.cross` and `stats.gain` together. Each chain deletion recomputes the two energy ratios and the [signed control](../formulas/signed-cross-kinetic-control.md). Positive gain favors Star14. Three sign disagreements in A and two in B occurred despite normalized overlaps above .997. Both runs found positive controlled gains, $3.63\pm0.31$ and $3.98\pm0.27$ µHa/e, with the same native implementation. The [research log](../../log/2026-12-27-X-heg14-star-pair-Codex.md) records the pilot and split warnings. A's raw gain shifted by $2.18\pm0.92$ between halves. Weighted kinetic residuals reached $2.62\times10^5$ µHa/e. Check `kineticTails`, autocorrelation, blocks, starts, time splits and signed denominators before interpreting a small paired error. Absolute energies need their own errors and verifier runs.

## Changes

2026-12-29, Codex. The [paired rs 30 comparison](../../log/2026-12-27-X-heg14-star-pair-Codex.md) concerns frozen checkpoints at that density. The [rs 40 attempt](../../log/2026-12-27-X-starpair-sc14-rs40-approved-muse.md) used a separate, unpaired screen.
