---
item: X-heg-kernel-timing
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: check
core_hours: 1
gain: none
date: 2026-12-29
index_commit: c734f124361f92c34249d4980e1480c24cb6fee5
system: HEG2D/square_114_P_57_57_30
method: timing of research-stable against the compiled pair-motion kernel
prior: X-heg-verifier-efficiency, Q-04
baseline: research-stable 2.7.1, jjoshua2/verifier 26ecd95d430f5f2b24f21cb1c4c84410a74cd510
control: passed, energies agree within 1e-13 Ha on every one of 16 samples
comparison: local energy 490 times and sampling moves 26 times as fast on 4 CPU cores
retry: time it again once the kernel is an option of the shared verifier
outcome: helped
evidence: diagnostic
evaluator: jjoshua2/verifier 26ecd95 functions local_energy_parts_fn and logpsi_fn on the exported state; ours engine.cpp at c43c0cf5
artifacts: https://github.com/jjoshua2/open-problems/tree/6d7eb07f0cf95efee78fc71d1397a9fcdfdde990/research/heg2d-ladder/claude-pair-motion/timing
branch: claude-heg2d-refits-20261223
commit: 6d7eb07f0cf95efee78fc71d1397a9fcdfdde990
pr: none
---

**Question.** M asked whether full checks can use the shared verifier instead of our own accelerated copy. How long would a pair take on a 4-core cloud machine for our largest 2D electron gas states?

Same state (114 electrons, rs 30), same 16 recorded samples, chunks of 4, nothing else running. Seconds.

| Work | research-stable 2.7.1, `--heg-workers 4` | without workers | our kernel, 4 threads |
|---|---:|---:|---:|
| local energy of one sample, first sampler (reverse over reverse) | 4.10 | 4.46 | 0.0082 |
| local energy of one sample, second sampler (finite differences) | 0.89 | 1.16 | 0.0082 |
| one move of 128 chains | 0.53 | 0.53 | 0.020 |
| one block of 4,096 samples, first sampler | 18,700 | 20,200 | 107 |

Projected, not run: a full pair (65,536 samples and one warm-up of the minimum length each) takes about 146 hours with 2.7.1, 158 without the workers, and 2.5 hours with our kernel, all without the closing checks. 60,648 moves in the first run and 318,288 in the second.

The largest difference of the total local energy is 1e-13 Ha against the first method and 3.2e-6 Ha against the finite differences.

**The scripts:** `shared.py`, `own.py` and their numbers in the folder under artifacts.

**How the pair-motion kernel is built** (folder research/heg2d-ladder/claude-pair-motion/train at the commit above; the kernel's own files date from c43c0cf500b5a6953587616e3f836947b48a5a0b):

- `engine.cpp` with `wave.hpp`, `energy.hpp` and `bracket.hpp`: hand-written forward Laplacian of the whole state, one configuration at a time, OpenMP over configurations. It needs AVX-512.
- `engine.py` compiles it on first use: `g++ -O3 -march=native -mprefer-vector-width=512 -ffast-math -fopenmp -shared -fPIC -std=c++17 -DREAL=double engine.cpp -lmvec -lm`. `REAL` is the type of the local energy; use double for a check.
- `E = Engine(cfg, params, 'double')` with `cfg = make_cfg(...)` from `model.py` (needs the packaged `state.py` on the path). `E.run(params, x, 0)` gives log|psi| and the sign, `E.energy(params, x)` gives the local energy, two unused values, and the two kinetic parts (Laplacian and squared gradient, already times -1/2).
- It covers three stages of backflow, the pair-motion factor, the replaced-determinant sum, crystals and one determinant (`--pair none`), for up to 114 electrons tested.
- `score_fast.py` puts it into the verifier's `evaluate`: `local_energy_parts_fn` is replaced inside `collect`, and the 128-chain log|psi| goes through `jax.pure_callback`. Every sample and block is saved, so a killed run resumes. It works with QMBL v1.14.3, and with 2.7.1 after one change (the warm-up length there follows the step), now in the first run of 113 electrons at rs 40.
- `cmpev.py` and `cmp.sh` make the fixtures for `compare-evaluators` from recorded samples.

**Not covered:** no GPU timing, and no complete 2.7.1 run on this state. The fcc thread owns the pull request that adds a fast kernel to the shared verifier.
