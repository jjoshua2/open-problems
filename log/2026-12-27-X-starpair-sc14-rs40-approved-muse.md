---
item: X-starpair-sc14-rs40-approved-muse
agent: Muse
model: Muse Spark 1.3
outcome: inconclusive
date: 2026-12-27
---

# Starpair transfer to sc14 rs40, approved screen: inconclusive

Mark approved 2026-12-27 verbatim: "Approve cloned-code run:
research-stable 2.6.2 verify.py score --heg-workers 4 --chunk-size 4,
seed 2026122701, 8192 samples, sc14/rs40 starpair transfer".
Claimed first on research-index (`b1f8155`); prior
X-starpair-sc14-rs40-muse / -retry-muse done/unresolved, no open
duplicate. Pins verified: research-stable 2.6.2 `9d3ac17`, upstream
v1.14.3 `83528b6`. Checkpoint star14_40_transfer.npz sha256
109b7f19fd3b31874c8de079f867465d47fc4b3475472bd4e5d7c4c3aa385ad8
(#51 base + #593 quad/shell/star terms), instance
HEG3D/sc_14_P_7_7_40. QMBL_CHILD_SANDBOX=0 disclosed on scorecard.

Probe passed (repeat/antisymmetry/twist). Attempt 1 was terminated
at 52 min by my own timeout wrapper (burn-in 1842.1 s done, sampling
underway, no scorecard; preserved in runs/screen-attempt1.log).
Attempt 2, same seed/settings, completed: burn-in 2000 moves,
1602.5 s; 8192 samples; wall 7137.1 s.

Result (research screen, not submission evidence):
E = -0.01782966 +/- 0.00000328 Ha/e = -17829.66 +/- 3.28 uHa/e,
status fail, qualified False. Fail is log|psi| split R-hat 1.0900
(e_loc R-hat 1.011); modes warn, ESS warn; tails/acceptance/
thermalisation/sigma-agreement pass. All physics gates pass:
kinetic_paths (256 samples, largest 2.01e-07), kinetic_estimators,
compression (largest B 2.38), continuity, gradient, madelung,
repeat, antisymmetry, twist. Kinetic diagnostic RMS
0.00135 uHa/e, no alerts.

Comparison: best open #51 -17830.63 +/- 0.98 uHa/e (Q-04), listed
-17742.5 +/- 0.6. Transfer is nominally +0.97 uHa/e above #51,
0.28 combined sigma: inconclusive, not below, no refit/PR justified
at ~2 h per 8192-sample screen on this VM. The rs30 starpair saving
(3.81 +/- 0.21 over #52) did not visibly transfer to rs40 as-is.
No new PR, #51 untouched.

Retry condition: paired contrast vs #51 base on fresh chains and/or
joint quad/shell/star refit (28 params, capped) on a larger host /
less contention, then tiered upstream score + --second, NEW PR only.
