---
item: X-bcc64-order100
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T03:02Z
branch: gas-order-robust
index_commit: 2789f601cd627268622a33f9958f191165a14728
system: HEG3D/bcc_64_P_64_0_100
method: Track Bragg order, log amplitude, energy and paired gain throughout fresh extended trajectories of the frozen joint round, compare with the two archived tests
prior: E-436, X-bcc64-joint100 and X-bcc64-reverse100. Independent test +0.04476 +/- 0.02556 microHa/e, mixing and mode warnings
baseline: PR 457 parent 49f5be37 at -7696.383 +/- 0.063 microHa/e and joint 27afc17d, strict double b306f836
change: New longer pilot with dense order trace and fixed stride for paired energy. Keep earlier estimates separate. Measure autocorrelation and sensitivity by start, time and order
gate: Inspect first and last quarters, split R-hat, between-start gaps and kinetic checks. Flag 3 SE discrepancies and R-hat above 1.01. Diagnostic only. Even a gain above 0.03 microHa/e and 3 errors needs independent confirmation
budget: Seed 1006411, 12 ordered plus 12 uniform starts by 1024 blocks with same burn and moves as previous test. Compare parent every fourth block. No pooling, refits or changes to queued submissions
---

**Closed 2026-12-30 UTC.** The longer pilot reduced order R-hat to 1.007. Gain +0.0370 ± 0.0355 µHa/e. No replacement of #457. [Log and evidence](../log/2026-12-30-X-bcc64-order100-Codex.md).
