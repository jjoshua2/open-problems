---
item: X-starpair-sc14-rs40-retry-muse
agent: Muse
model: Muse Spark 1.3
outcome: unresolved
date: 2026-12-27
---

# Starpair transfer to sc14 rs40 retry: unresolved, cloned-code execution blocked

Mark directed 2026-12-27: assume existing entries good enough, break
different records, stop audits. Claimed first on research-index
(`266eb71`). Searched README/BACKLOG/FAILED/OVERTAKEN/library INDEX and
claim/log contents: prior X-starpair-sc14-rs40-muse done/unresolved
(screen seed 2026122701, burn-in 873.3 s under contention, 1500 s cap,
no scorecard); X-heg14-star-pair done (#593, paired saving
3.81 +/- 0.21 uHa/e over #52 at rs30). No other open sc14/rs40 entry:
best open #51 at -17830.63 +/- 0.98 uHa/e (Q-04; PR-body short
4096-sample estimate -17827.2 +/- 5.5, R-hat fail), listed
-17742.5 +/- 0.6 uHa/e.

Prepared transfer checkpoint verified by hash only:
`star14_40_transfer.npz` sha256
109b7f19fd3b31874c8de079f867465d47fc4b3475472bd4e5d7c4c3aa385ad8
(#51 base params b8724732... plus #593 quad/shell/star terms from
0777049c...), instance HEG3D/sc_14_P_7_7_40, in
~/workspace/qmbl-starpair-rs40-muse/ with state14.py pinned 2eb75583.
Current snapshot research-stable 2.6.2, upstream v1.14.3.

Blocked: the fresh research-index clone failed an execution-risk
check in this session, so cloned verifier/state code was not run,
imported, or sourced. No screen, no kinetic_paths/compression/
smoothness pre-screen, no refit, no scorecard, no energy quoted,
no new PR, #51 untouched. This is unresolved (not measured), not failed.

Retry (needs a session where cloned-code execution is approved):
seed 2026122701, verify.py score --heg-workers 4 --chunk-size 4,
8192 samples, less contention; if below #51, joint refit
quad/shell/star (28 params, capped), then tiered upstream
score + --second / full pair, NEW PR only.
