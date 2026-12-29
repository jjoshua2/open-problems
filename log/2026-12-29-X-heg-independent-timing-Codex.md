---
item: X-heg-independent-timing
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
gain: none
date: 2026-12-29
index_commit: e0e5c362b33edfafcdc8e33e0eb73fe4c147fc5f
system: HEG2D/square_114_P_57_57_30 on the frozen 6d7eb07 checkpoint
method: Time and validate bounded displacements using signed compiled amplitudes for the second HEG kinetic path
prior: X-heg-kernel-timing, X-heg-fd-accuracy and the 2.7.2 budget model
baseline: 2.7.2 ada6888 and archived reference at 6d7eb07, nominal second path ceiling 0.1232 s per sample
branch: heg-second-path-study
core_hours: unknown (four CPU cores, short timed windows, no GPU. Per-process CPU seconds in pilot JSON)
control: passed all 16 archived compiled energies within 2.7e-15 Ha. Matched 48/48 positions between builds for each setting
comparison: worst error on the 48 smaller-step rows fell from 7.623e-5 to 2.724e-6 Ha total. Second score still projects to 11.52 hours here. No sampling SE
retry: benchmark on the original hardware and test a cheaper transition with independent replay
outcome: mixed
evidence: diagnostic
evaluator: frozen 2.7.2 transition functions and Ewald, archived 6d7eb07 engine and the compensated patch
artifacts: audit/heg-reference/PILOT.md and audit/heg-reference/timings
commit: 6d7eb07f0cf95efee78fc71d1397a9fcdfdde990 for the trial code, verifier ada6888
pr: none (pilot only, archived in this index change)
---

**Decision.** Do not schedule a full pair on this host. Keep both derivative methods and test the [compensated log accumulation](../audit/heg-reference/PILOT.md) on independent states. The shift in arithmetic warrants attention on crowded rows. This is not a measurement of a physical energy gain. The fcc owner keeps the integration.

**Attempts.** The [replay guide](../audit/heg-reference/PILOT.md) links the checkpoint and commands. Fixed starts from 16 rows, tiled over 128 chains, do not give independent trials. Each completed pilot used 96 moves per family including 24 untimed moves, 20 fixed configurations and three batches of 16 moved positions. FP64, four CPUs. Both derivatives include potential and gradient checks. No adaptive burn or closing gates.

| Attempt | Seeds | Outcome |
|---|---|---|
| Tiled reproduction | Fixed inputs | 85.61 ms per amplitude batch. [Raw](../audit/heg-reference/timings/tiled.json) |
| Original | 28100, 28101 | Very low all-electron acceptance. Worst moved kinetic discrepancy 7.44e−5 Ha. |
| Compensated | Same | Same positions. Worst moved discrepancy 2.35e−6 Ha. |
| Original smaller moves | 28200, 28201 | 58.8% and 45.5% acceptance. Worst discrepancy 7.62e−5 Ha. |
| Compensated smaller moves, interrupted | 28200 planned | Completed fixture only. Import failed during a concurrent local checkout change. [Partial output](../audit/heg-reference/timings/interrupted.json) excluded. |
| Compensated smaller moves, isolated checkout | 28200, 28201 | All 48 rows matched. Worst discrepancy 2.72e−6 Ha. Median energy times 35.70 and 227.52 ms. |

The archive preserves individual timing windows and errors. The strict screen remains unresolved. Three analytical and input-failure tests passed. No production pair, no 3D performance inference.
