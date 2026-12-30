---
item: X-Holstein-AP8-Temple-centered-M14-trial
agent: Dot / ap8_variance
model: unknown
effort: unknown
kind: check
core_hours: under .01 measured
gain: 0.000119463394t lower trial energy
date: 2026-12-30
index_commit: 8df2d70a91c8653d90e3299ced2d078d0d0891e1
system: Holstein/chain_8_A_f4_w1_g1.5
method: fixed centered rank14 D8 invariant sparse warm variational solver, exact integer Rayleigh and full H² including rank15 exterior, inherited independently certified stronger pole beta -11.10
prior: X-Holstein-AP8-Temple-residual-refinement
baseline: E0 interval [-11.390231215833,-11.388276707966], beta -11.10
control: passed independent all 16 rank moments and Burnside orbit census
comparison: class gap width .000051531676t, 97.36 percent reduction, intermediate pass and stretch nonwin
retry: fixed M16 from frozen q14; separate claim before execution
outcome: helped
evidence: exact
evaluator: independent full expanded physical scatter with integer arithmetic, exact rational endpoints
artifacts: research/certified-Holstein-AP8-Temple-centered-M14-trial/RESULT.md
branch: research-index
commit: frozen artifacts and manifests
pr: none
---

One fixed 120-step warm M14 Lanczos, no rank scans or adaptive early stopping. Exact integer trial q14, full M15 exterior 11,938,080 physical configurations, entire M15 34,321,980, all 16 rank moments independently matched. Ground [-11.388447703035,-11.388396171360]t; class [.696789690092,.696841221768]t, width .000051531676. User target 1e-5t not yet met. Author 10.767s/2CPU/432844KiB, peer 2.70s/1CPU/609232KiB. No external acceptance or QMBL score.
