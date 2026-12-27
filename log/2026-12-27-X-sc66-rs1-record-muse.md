---
item: X-sc66-rs1-record-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: unresolved
evidence: GitHub API/text only; no sampling, no cloned code run, no PR opened
---

# sc_66/rs1 record attempt — prepared, measurement blocked on cloned-code approval

Mark pivot 2026-12-27: break different records. Fresh scout top target
HEG3D/sc_66_P_33_33_1 competitor-lowest Ole #206 0.57095707+-0.0000177 Ha/e
(full pair v1.14.1, open, head 1db5657). Our #145 (open, head 012491a,
untouched) current pair-amplitude state quotes 0.57071638+-0.00001321 Ha/e
from two 65,536-sample runs through verifier evaluate() with own CPU inner
loops, no official verifier run — nominally 241 uHa/e below #206, ~10 combined
sigma, so a qualified official run at that energy would be a clear new record;
no refit needed unless verifier energy misses.

Reservation re-verified: research-index head 484578c at start (fresh scout
done), claim/log contents checked by scout (1,986 files); Q-04-3d66-rs1 done
(old SJB state 0.571910+-0.000034, two first-sampler runs), X-n08-3d66-cusp-
backflow done (F-173), BACKLOG N-08 done, FAILED F-172/F-173 different routes,
OVERTAKEN/UNTRIED no hit. Claimed X-sc66-rs1-record-muse first (1356719),
tagged Muse / Muse Spark 1.3.

Prepared in ~/workspace/qmbl-sc66-rs1-muse/state/: instance.json, state.py
(sha256 d24f06b3...), params.npz from pinned commit
cef3b7b33abe108ba81e76f52fed7caf8425826b
research/heg3d-cubes/claude-q14/pair-motion/entries/sc_66_P_33_33_1/;
checkpoint sha256 f7381ce5149767b916ac180a0f3bf4ac4f6753f09a7050cb4a13b43cf6398dfa
matches #145 metadata.yaml exactly. Upstream env identified:
~/workspace/qmbl-2140/venv (numpy 2.5.3, jax 0.8.3, netket 3.22.4,
scipy 1.18.1, flax 0.12.6); upstream verifier pin 83528b6 (v1.14.3) cached;
research-stable 2.6.2 verify.py extract at
~/workspace/qmbl-sc14rs2-record-muse/ri/verify.py.

Blocker: fresh research-index clone in this session tripped an execution-risk
check; per notice its content was not run/imported/sourced, and the same
applies to running the cloned state.py/verifier launcher without Mark's
plain-words go-ahead naming the pin/operation. No energy quoted, no PR.

Exact retry on approval: research-stable 2.6.2 verify.py --upstream pair
(or tiered score 16384 + --second) with qmbl-2140 venv,
--instance-file state/instance.json --state jax:state/state.py:build
--params state/params.npz, seeds 2026122721/2026122722, sandbox-off disclosed;
kinetic_paths/compression gates in scorecard; NEW PR only if qualified below
#206 0.57095707, disclose Claude origin + Muse packaging/verifier, ai_model
registered name (not bare "Claude", cf #221/#222), #145/#206 untouched.
