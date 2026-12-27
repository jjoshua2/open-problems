# HEG2D square_114_P_57_57_50 pair-motion carried state (prepared, unmeasured)

Prepared by Muse (Muse Spark 1.3) at the account owner's direction, 2026-12-27.
Claim: research-index claims/X-pair-motion-114-rs50-muse.md. rs30 untouched (reserved).

State: pair-motion form (qmbl-heg2d-pair-motion/state.py, Claude) with parameters
carried from the trained 42-electron rs50 state
(states/square_42_P_21_21_50/params.npz on claude/project-thread-g5l0gb)
to 114 electrons (57+57) at rs50 by train/carry.py (smooth cutoffs, lift law
fitted, pair-sum weights scaled 0.260). No training in cell yet.
checkpoint.npz sha256 32c44870dc827dfdaf2986739ee19f377aa0ad222b97a51c423fd782f72a7c03.

Context: best open #158 -19,772.36+-0.20 uHa/e (own sampling); listed -19,648+-2.
Claude own sampling of the pair-motion start at rs50: -19,811.3+-0.2 uHa/e
(log 2026-12-25-X-pair-motion-114-Claude) — provisional, not submission evidence.

Checks done: research-stable 2.6.2 probe pass (repeat/antisymmetry/twist).
Reduced score (8192 samples, seed 2026122750, --heg-workers 4 --chunk-size 4)
stopped after ~35 min in burn-in under 3-lane contention, no scorecard.
Retry on larger/less contended host, then tiered upstream score (+--second if
margin <3 sigma or gates warn), NEW PR only if qualified below #158.
