---
item: X-light-audit-66-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: helped
date: 2026-12-27
---

# Light audit #66 under research-stable 2.5

Verifier check: research-index head 18d80c2 snapshots research-stable 2.5
(jjoshua2/verifier 72f6500) with upstream QMBL v1.14.3 (83528b6).
2.5 adds non-scoring pointwise kinetic diagnostics (heg_diagnostics.kinetic,
RMS/peak, splits by pair distance/log amplitude, <=8 step-doubling checks)
and optional --heg-residuals held-out residual analysis. Scoring, thresholds,
samplers and budgets unchanged. Note: jjoshua2/verifier research-stable branch
already has a 2.6 commit (4014328, spin memory/replica probabilities) not yet
synced into research-index; do not use it until snapshot updates.

PR #66 HEG2D/square_57_P_57_0_20 open, head 7504c17 unchanged,
checkpoint 567edffb matches metadata and audit queue.
Entry -46,223.11+-0.71 uHa/e rests on Q-04 two accelerated first-sampler
runs (65,536 each, pass/qualified), second sampler not run: not a 2.5
standard first+second pair. Listed -46,070.0; FN-GFMC projected -46,185.
Competing open #408 quotes -46,268.3+-0.4, ~45 uHa/e lower, so same-state
new PR adds no evidence. No new PR, #66 untouched.
Retry only if #408 invalidated/withdrawn: full 2.5/upstream first+second
pair for 567edffb, new PR only.
