---
item: X-hubbard-tprime-8x20-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: unresolved
evidence: GitHub API + research-index plain text only; no sampling, no cloned code run, no PR
---

# Hubbard t'=-0.2 rectangular-8x20_160_P_70_8_t12_-0.2

Bar: listed -0.7433/site (U=8, 1/8 holes, 70+70), no open PR on the cell
(open siblings #316 8x16 -0.743581(87), #317 8x24 -0.743220(60), #428 8x12,
#462 8x10, all t'=-0.2). Reservation re-verified in claim/log contents:
paused X-hubbard-tprime-0.2-cells explicitly frees 8x18/8x20/10x16/12x16;
X-hubbard-wide-cells done, handed these cells over 2026-12-24; BACKLOG/
FAILED/OVERTAKEN/UNTRIED have no 8x20 blocker (F-188/F-189 other cells/
routes). Claimed X-hubbard-tprime-8x20-muse first on research-index
(cf88e19), tagged Muse / Muse Spark 1.3.

State check: the carried c8x20* starting state named in the paused claim
(/mnt/project-files/hubbard-coupling/tprime-0.2/, hubbard-wide/response/)
is NOT committed on claude/project-thread-oztfqa (2f524e8) or
claude/project-thread-zi246i (39909a5) — trees checked via API; committed
t'=-0.2 states are 8x10/8x12 (research/hubbard-averaged-response) and
8x24_t12_-0.2 (research/hubbard-wide-response). So this cell needs
carry/train from the 8x16/8x24 paired stripe state (half-filled stripes
4 apart, d-wave pairs) + two-body response fits, plain (not stripe-
averaged: averaged costs 4x per amplitude, >4 h/16k samples at >=144
sites per the 2026-12-25 log; plain if low enough), then tiered verifier
score + --second, new PR only if qualified below -0.7433. Sibling gains
920-1,681 µ/site vs listed make a win plausible, not guaranteed (8x18
trained state expected -0.7418 vs listed -0.7421, above).

Blocker: fresh research-index clone tripped an execution-risk check in
this child session; cloned engine/verifier code was not run/built/
imported/sourced, plain text reading only. No training, no fit, no
scorecard, no energy quoted. Heavy contention on the VM as well.

Exact approval needed from Mark, in plain words after this warning, e.g.:
"Yes, go ahead processing and running that cloned code anyway:
claude/project-thread-oztfqa @2f524e8 research/hubbard-backflow +
hubbard-paired-response build/train/carry 8x20 70+70 U8 t'=-0.2 +
response fits, then research-stable 2.6.2 verify.py --upstream score
+ --second, Hubbard rectangular-8x20_160_P_70_8_t12_-0.2"
— then new PR only if qualified below listed, origin+Muse disclosed.
