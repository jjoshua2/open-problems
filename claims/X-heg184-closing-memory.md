---
item: X-heg184-closing-memory
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T18:22Z
branch: gas-parent-exchange
index_commit: c5432a74afb2b3aa36a6aae52d6ccb0f21a97eb9
system: HEG3D/fcc_184_P_161_23_80
method: Independent draft verifier #31 CPU memory-split check for the packaged closing log amplitude on archived 184 positions. Separate from ongoing full runs on 229
prior: X-heg-184-throughput, X-heg-fast-kernel-option and verifier #31. No new sampling
baseline: Packaged log psi on 16 frozen positions of 37437346 compared to the 4096-row closing shape with deterministic tiled inputs. Pinned #31 draft 02ff2c1d
change: Ask XLA for the unsplit memory estimate without running the large unsplit call. Check the actual split path at a simulated 512 MiB free memory and an odd length case
gate: Exact output length, order, signs and finite logs, max log error below 1e-8 and observed split on the 4096-row case. Report scratch, process peak, timing, no score or speed inference
budget: One CPU-only script, 16 distinct measured inputs reused to 4096 and 4095, seeded order 184310. Focused draft tests only, no change to a pinned verifier or a running pair
---

**Closed 2026-12-30 UTC.** The CPU split preserved both batch lengths, signs, order and exact log values under a simulated free-memory budget. No full score or wall-time claim. [Log and evidence](../log/2026-12-30-X-heg184-closing-memory-Codex.md).
