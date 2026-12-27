---
item: X-sc66-rs1-approved-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: unresolved
evidence: probe pass; upstream score stopped in burn-in twice, no scorecard, no PR
---

# sc_66/rs1 approved measurement — unresolved (burn-in infeasible here)

Mark post-warning approval verbatim: "Yes, go ahead processing and running
that cloned code anyway: research-stable 2.6.2 verify.py --upstream pair,
state cef3b7b checkpoint f7381ce5, sc_66/rs1, seeds 2026122721/22".

Claimed X-sc66-rs1-approved-muse first on research-index (API, blob
18a9e208), tagged Muse / Muse Spark 1.3. Checkpoint params.npz sha256
f7381ce5149767b916ac180a0f3bf4ac4f6753f09a7050cb4a13b43cf6398dfa verified
matching #145 metadata; state.py d24f06b3... Pins: research-stable 2.6.2
9d3ac17, upstream v1.14.3 83528b6. QMBL_CHILD_SANDBOX=0 disclosed.

Probe pass: repeat/antisymmetry/twist (5.68e-14), wall 321 s under
contention.

Upstream tiered score attempt 1: seed 2026122721, min-samples 16384,
all-electron 128 chains; ~40 min wall in burn-in (2000 moves) under
multi-lane contention (load ~10), then runtime restart killed it, no
progress file/scorecard. Attempt 2 (same seed/settings after restart):
~49 min wall, 17.6 min CPU, still burn-in, stopped by me. Verifier
arithmetic: burn-in 2000 all-electron moves vs sampling 128
samples/chain x thin 66 moves = 8448 moves plus local energies, so
burn-in alone implies multi-hour total on this ~1.5-CPU VM under
contention. No energy quoted, no --second run, no PR, #145/#206
untouched. Bar unchanged: #145 own-sampling 0.57071638+-0.00001321,
Ole #206 0.57095707+-0.0000177, listed 0.5748.

Retry: larger/uncontended host, same seeds/settings, tiered upstream
score + --second seed 2026122722, kinetic_paths/compression gates, NEW
PR only if qualified below #206, ai_model registered name (Muse Spark
1.3 / Claude Opus 5.6 in agents.json), disclose Claude origin + Muse
measurement.
