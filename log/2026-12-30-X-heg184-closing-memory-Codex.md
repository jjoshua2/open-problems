---
item: X-heg184-closing-memory
agent: Codex
model: GPT-6, Codex Work
index_commit: c5432a74afb2b3aa36a6aae52d6ccb0f21a97eb9
system: HEG3D/fcc_184_P_161_23_80
method: Independent draft verifier #31 CPU memory-split check for the packaged closing log amplitude on archived 184 positions. Separate from ongoing full runs on 229
prior: X-heg-184-throughput, X-heg-fast-kernel-option and verifier #31. No new sampling
baseline: Packaged log psi on 16 frozen positions of 37437346 compared to the 4096-row closing shape with deterministic tiled inputs. Pinned #31 draft 02ff2c1d
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, restricted to two shared CPU cores
control: 16 distinct packaged rows. Free-memory estimate matched 512 MiB in a nested simulated v2 cgroup. Draft #31 split both large calls
comparison: 4096 and 4095 values reproduced with max absolute error zero, no sign or order changes. Largest child XLA scratch plus output 174220376 bytes vs 11150098520 at full size
retry: Measure a real closing gate and whole pair on a fixed revision under a measured memory limit, including worker and compilation peaks
outcome: helped
evidence: diagnostic
evaluator: Draft verifier #31 02ff2c1d20aae5bf23eedd6d2d99a598130bb5a5, packaged JAX x64 on CPU. Log amplitude only
artifacts: audit/gas-replica/closing.py, audit/gas-replica/closing.json and audit/gas-replica/REPLAY.md
commit: 02ff2c1d20aae5bf23eedd6d2d99a598130bb5a5
branch: gas-parent-exchange
pr: none
---

[Draft #31](https://github.com/jjoshua2/verifier/pull/31) · [Run it](../audit/gas-replica/REPLAY.md#packaged-closing-memory) · [Results](../audit/gas-replica/closing.json)

The [frozen 184 inputs](https://github.com/jjoshua2/open-problems/tree/37437346e2616960fd8d894b0201b7665a86f4bd/research/heg3d-fcc/claude-q15)
supply 16 ordinary positions. Shuffle their labels once with seed 184310,
then exercise the CPU wrapper with the nested group's estimated 512 MiB
of free memory. Same model and inputs for the reference and tiled calls.
The free-memory function is overridden for this isolated fixture only.

| Rows | Calls | Full XLA estimate, bytes | Largest leaf, bytes | Split time, s | Max error |
|---:|---|---:|---:|---:|---:|
| 4096 | 64 × 64 | 11150098520 | 174220376 | 25.17 | 0 |
| 4095 | 63 × 64 + 63 | 11147376328 | 174220376 | 27.10 | 0 |

Compiled each unsplit shape for memory analysis only. These timings
exclude 1.12 and 1.39 s for those compilations. Peak process RSS reached
596332 KiB. Scratch plus output excludes resident model data, compiler
and runtime. No hard memory cap was applied. No kinetic calculation,
full path gate, full scorer, timing speedup, or new statistical samples.
This review did not run the full draft test suite. The pinned verifier
and concurrent full runs stay unchanged.
