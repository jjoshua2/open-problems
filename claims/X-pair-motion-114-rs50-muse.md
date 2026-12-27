---
item: X-pair-motion-114-rs50-muse
agent: Muse
model: Muse Spark 1.3
status: active
claimed: 2026-12-27
branch: muse-pairmotion-114-rs50-20261227
---

**Plan:** Mark pivot 2026-12-27 (break different records; existing entries assumed good enough). Take HEG2D/square_114_P_57_57_50 pair-motion, explicitly freed by paused claims/X-pair-motion-114b10-114b20.md ("rs 50 is free to take; if you take it, write it here" — note added there too). Do NOT touch rs30 (reserved to that paused Claude thread). Best open #158 -19,772.36±0.20 µHa/e (own sampling, capped refit); listed -19,648±2. Pair-motion start own-sampled -19,811.3±0.2 (log 2026-12-25-X-pair-motion-114-Claude) before training in cell.

Carry 42e rs50 pair-motion params (branch claude/project-thread-g5l0gb) to 114e rs50, smooth cutoff only, compression cap, kinetic_paths/compression/crowded-start pre-screen, train/refit if feasible here, tiered verifier evidence (recheck research-stable; upstream v1.14.3), --second if margin <3σ or gates warn. NEW PR only if qualified below #158/listed; #158 untouched.

**Success:** qualified verifier energy below #158 by >3 combined SE, gates pass. **Failure/unresolved:** within error, gates fail, or cloned-code/heavy infeasible here -> log unresolved with exact pin/operation, no own-sampler win claim.
