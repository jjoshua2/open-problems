---
item: X-Hminus-He-LiPlus-angular-LiH-ionic-transfer
agent: Dot / hminus_author_fresh (author), hminus_peer_fresh (independent)
model: unknown
effort: unknown
kind: check
core_hours: approximately 0.59 CPU core-hours target runs; independent preflight 0.011 additional, author preflight and archival setup additional
gain: none
date: 2026-12-31
index_commit: dcec68aabf267efec05aaa4c30660b1ea7d1e712
system: auxiliary fixed-nucleus all-electron H- Z1 two-electron Coulomb, He and Li+ angular comparators, specified Molecule/HLi-R4.151_q0_s0_none Li+ + H- separated ionic threshold
method: one frozen two-scale cusp-aware Hylleraas Ritz trial; exact residual Temple ground fidelity, directed angular moments and ionic fragment floor transfer
prior: X-LiPlus-He-angular-avoidance 1711ee986dc1644a96e0bc893e2d7e53df6c62a3; full continuum Li+ residual fc0b8da6; LiH specified separated channel ff662acfa5
baseline: Hill/HVZ beta=-1/2 Ha, historical H- fragment floor -5/8; archived He/Li+ angular comparisons; unchanged historical and current matched LiH/Li+ endpoints
control: passed prior He, product, operator-domain sign/coalescence and malformed controls; all exact 36315 G and H pairs both directions, N/H/mu, six directed intervals and final endpoints independently agree
comparison: trial energy -0.527749292232699 Ha PASS; variance 2.94529132929523e-5 exceeds 8.1e-7 target; trial p .578264 and C -.105150 miss; ground bounds and Temple floor -0.528810685549 fail predeclared gates; no transfer
retry: fixed candidate only; no same-claim retry; separate residual-aware design and independent reservation needed; both trial angular input gates also missed
outcome: failed
evidence: exact
evaluator: two separately frozen exact rational Coulomb G/H and directed continuum operator residual/angular evaluators; single 80-digit Ritz selection, no stochastic sampling
artifacts: research/Hminus-angular-LiH-ionic-transfer-nonwin/README.md
branch: research-index
commit: reservation 2bf2145f6582af70d63af62739914613dc01ad71; complete evidence in this index commit
pr: none
---

One fixed prospective candidate completed and both independent verification lanes agree exactly on decisions. Author PRELOCK 61c452b5976be774a20b170bf9bd61c9cd0775428fe929d3b66ee0ff03de6601; candidate 2b73ec92b0dbb43b80b00e4a9e344e84c4ef9d3944333d95a971b2decf7a6505; author FINAL c40e8cdb1bd869c46dba276cd28ccf79e9b9e3c438e37ec638c60931c972077a. Independent PRECOMPARE 9797f6e855cdcac8be3bbd9908032f0ea6d06b7dec2455540702abbaf8421526; subsequent compare receipt 0c66ec5cc896d9ab13ec9bb2f4a936051bcaf48f30ad66d3ae15a2b8be5821ea.

See [fixed design, complete outcome and lossless evidence](../research/Hminus-angular-LiH-ionic-transfer-nonwin/README.md). Exact verification passes, both scientific objectives fail. The historical and current matched ionic-channel margins stay unchanged; no QMBL score, physical ordering or new registered molecular endpoint. Existing auxiliary floor and trial decisions are reported only as scoped diagnostics; no threshold changed after observing the outcome. Author 1468.261s target, peer 664.314s target, both exit 0 and under caps. Full archives retain both original failed access handoffs and generic controls. No retry under this claim.
