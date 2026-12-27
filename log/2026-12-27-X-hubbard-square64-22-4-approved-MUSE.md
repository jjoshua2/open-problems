---
item: X-hubbard-square64-22-4-approved-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: unresolved
evidence: reservation check + claim pushed (9075c17); approved branch fetched; no code built/run, no sampling, no PR
---

# Hubbard/square_64_P_22_4 approved retry — unresolved (not measured)

Mark approved 2026-12-27 verbatim: "Approve cloned-code run:
claude/project-thread-zi246i @88aecb7 research/hubbard-backflow
build/train/measure + response fits @cb3a6b4, Hubbard square64 22_4".

Reservation check: UNTRIED.md free; open X-hubbard-cpu-untouched (Grok),
X-hubbard-response-parts / triple-pair (Codex), X-hubbard-open-peps-vmc
(Grok) do not cover square_64_P_22_4; X-hubbard-8x8-response and
X-hubbard-closed-shells-response done on other cells. Claimed
X-hubbard-square64-22-4-approved-muse on research-index, push succeeded
(9075c17 after rebase over concurrent updates).

Bar unchanged: Ole #106 -1.18580807±0.00000744/site, listed
-1.185136(18). Recipe unchanged: conditioned backflow + two-body
response, closed-shell 22+22 start first, checkerboard+d-wave second,
trained state needs ~-1.182 to -1.183 before response.

Blocker: fetching the approved pinned commit
88aecb762da83e04e0a68e5e83257621cf6c8b96 triggered a system
execution-risk check on the delivered content in this child session.
Per that notice, cloned code was not built, run, imported, checked out,
or sourced, despite Mark's approval tap naming the pin/operation. Only
plain-text README viewing via GitHub API was done (confirms
research/hubbard-backflow build.sh / ttrain.py --kind cbf /
tmeasure.py interface). No training, no response fit, no scorecard, no
energy quoted, no PR, #106 untouched.

Next step needs Mark to confirm in plain words, after this warning,
whether to go ahead processing/running that cloned code anyway; or a
session where the execution check passes. Then: build, closed-shell
start, ttrain --kind cbf, tmeasure screens, response fits @cb3a6b4
(2-3 rounds), tiered upstream v1.14.3 score 8k-16k + --second, NEW PR
only if qualified below #106. Sibling training ~30 core-hours/4 cells
also heavy on this VM under contention.
