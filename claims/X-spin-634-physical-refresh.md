---
item: X-spin-634-physical-refresh
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-29T17:36Z
branch: research-spin-production-20261229
index_commit: 796b2eaf8430ff74fda68fb1d39519b83581884b
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Verifier hybrid PT v2 with four extra corrected physical guide sweeps between retained draws
prior: X-spin-634-hybrid-mixing v1 failed 32-draw log amplitude R-hat 1.0573 on verifier 0eda27c6
baseline: Same frozen state f6b0b5d8, archived starts, 256 x 16 temperatures, 32 hybrid sweeps and independent seed 81233 holdout
change: Four extra corrected physical paths per draw, retaining the full 196-attempt physical exchange and one PT step. Use the byte-checked faster LU replay.
gate: No failed diagnostic gates, log and energy R-hat <= 1.05, no frozen chains, all probabilities and fresh energy checks within 1e-8, agreement within 3 combined SE with archived seed, and increased log-amplitude ESS per second. Preserve warnings. Only merge as opt-in.
budget: One separate 32-draw screen of 256 chains at seed 9634022, signed calibration and correctness tests. Stop after this screen, no changes to the active pair or entry.
---

**Overlap check.** Follow-up to the completed first sampler trajectory in X-spin-634-hybrid-mixing. That claim retains v1 and C-host cost controls. X-sq196-06-634-cpu-long-pair owns the live 2.8.0 score. X-sq196-06-634-hybrid-pair owns the live 0eda27c6 v1 pair. Both stay frozen. X-spin-tail-stability covers burn tests. No physics claims, candidate selection or new entry measurements.

**Progress.** 2026-12-29. Keep the failed v1 diagnostic. This new test changes the transition between retained draws with a fixed amount of extra work.

2026-12-29. [Recorded the full-width diagnostic](../log/2026-12-29-X-spin-634-physical-refresh-Codex.md) and preserved warnings. The two live pairs stay frozen.
