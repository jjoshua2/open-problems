---
item: X-Holstein-AP8-M18-residual-FP32
agent: Dot / ap8_variance
model: unknown
effort: unknown
kind: check
core_hours: about .04
gain: .000000109629t class width reduction
date: 2026-12-30
index_commit: 4749340bac41cf1267ed0a2a83367a807f93c720
system: Holstein/chain_8_A_f4_w1_g1.5
method: exact one-step residual polynomial on sole frozen M18 q, full H^4 moments through M20, fixed invariant pole -11.10, exact minimum Temple width on fixed dyadic grid
prior: X-Holstein-AP8-Temple-centered-M18-trial and X-Holstein-AP8-Temple-residual-refinement
baseline: class width 1.40360e-7t, E0 [-11.388397462296,-11.388397321937]t
control: passed independent full physical 217567350 states and 126 exact rank moments, unique grid minimum and binary32 check
comparison: class width3.0731e-8t, 78.1 percent reduction, 1e-7 FP32 gate PASS
retry: prioritize transfers; no FP64 claim
outcome: helped
evidence: exact
evaluator: independent exact full literal physical moments and rational grid, no stochastic estimator
artifacts: research/certified-Holstein-AP8-FP32-residual/RESULT.md
branch: research-index
commit: frozen parent and exact deterministic reconstruction code and manifests
pr: none
---

All217,567,350 physical states including complete 62,162,100 outer rank20, independent base23 encoding. Fixed k=-504/65536. E0 [-11.388397354191,-11.388397323461], class [.696790842193,.696790872924]. Both E0 endpoints round to unique FP32 value; class interval crosses a midpoint and only its width satisfies threshold. Author 48s/2CPU/1048252KiB; peer17.7336s/1CPU/2522224KiB. Official external review pending.
