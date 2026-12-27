---
item: X-pair-motion-114-rs50-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: unresolved
evidence: research-stable 2.6.2 probe pass; reduced score stopped in burn-in, no scorecard; no PR opened
branch: muse-pairmotion-114-rs50-20261227
commit: 65b7ec9
---

# square_114 rs50 pair-motion: carried state prepared, measurement unresolved here

Mark pivot 2026-12-27 (break different records). Reservation check first:
claims/X-pair-motion-114b10-114b20.md (paused Claude) says "Please leave
rs 30 to this thread... rs 50 is free to take; if you take it, write it
here." Took rs50 only, note added there (ab15b1c), rs30 untouched.
No newer rs50 reservation in claim/log contents, BACKLOG/FAILED/OVERTAKEN
(F-056/F-058/F-148 are older capped/uncapped SJB routes, not pair-motion).

Target: HEG2D/square_114_P_57_57_50 (57+57, exact cell of #158).
Best open #158 -19,772.36+-0.20 uHa/e (own sampling, capped refit);
listed -19,648+-2. Claude own sampling of pair-motion start at rs50:
-19,811.3+-0.2 uHa/e (provisional only, ~39 below #158).

Done: carried trained 42e rs50 pair-motion params
(claude/project-thread-g5l0gb states/square_42_P_21_21_50) to 114e rs50
with train/carry.py (smooth cutoffs, lift law fitted, pair-sum scale 0.260,
pair-function fit rms 0.0005). Exported checkpoint.npz sha256
32c44870dc827dfdaf2986739ee19f377aa0ad222b97a51c423fd782f72a7c03,
packaged at packages/heg2d-114-rs50-pair-motion/ on branch
muse-pairmotion-114-rs50-20261227 @65b7ec9. Research-stable 2.6.2
(9d3ac17, upstream v1.14.3 83528b6 unchanged) probe: pass
(repeat/antisymmetry 9.1e-13/twist 4.5e-13).

Blocked: reduced score seed 2026122750, 8192 samples,
--heg-workers 4 --chunk-size 4, QMBL_CHILD_SANDBOX=0 disclosed, spent
~35 min in burn-in under 3-lane contention with no scorecard; stopped.
Own-sampler direct measure likewise too slow here. No energy quoted,
no PR, #158 untouched.

Retry: same checkpoint/instance on larger or uncontended host:
verify.py score --instance-file instance.json --state jax:state.py:build
--params checkpoint.npz --seed 2026122750 --min-samples 8192
--heg-workers 4 --chunk-size 4, then tiered --upstream score
(+--second if margin <3 sigma or gates warn; kinetic_paths/compression
pre-screen), train in cell if margin thin, NEW PR only if qualified
below #158.
