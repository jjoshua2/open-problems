---
item: X-hubbard-square36-24-4-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: unresolved
evidence: GitHub API/text only; no sampling, no cloned code run, no PR opened
---

# Hubbard/square_36_P_24_4 record attempt — unresolved (not measured)

Mark pivot 2026-12-27: break different records. Fresh scout target #4:
6x6 periodic, 24+24, U=4, competitor-lowest Alkaplan/Alex #37 (open,
untouched) combined pair 0.14858133+-0.0000207/site (first seed 21
0.14856341+-0.0000324 warn/qualified + --second seed 24
0.14859359+-0.0000268 pass/qualified, 131,072 samples each, verifier
d512739); listed 0.149256(31)/site, no variational row. Need 675 u/site
vs listed, any qualified amount below #37 to take the cell.

Reservation re-verified 2026-12-27: fresh scout checked claim/log
CONTENTS (1,986 files); UNTRIED.md lists this cell free;
X-hubbard-hfds-square36 done/failed (HFDS 6.0658+-0.0129 total vs
listed 5.37322, different route, branch
hubbard-x-hubbard-hfds-square36-20261225 @d36f961c2); open
X-hubbard-cpu-untouched / X-hubbard-open-peps-vmc (Grok) cover other
rows only. Claimed X-hubbard-square36-24-4-muse first on
research-index (9b11ed3), tagged Muse / Muse Spark 1.3.

Guardrail: #37 is the particle-hole mirror of a 12+12 state
(H(24+24)=H(12+12)+48 total), but Hubbard/square_36_P_12_4 is reserved
by open X-effort-trial ("leave variational states of these ten cells
alone"). So do NOT train/package a 12+12 state or mirror it; train the
24+24 sector directly only, as the failed HFDS lane did.

Route: conditioned propagator backflow (psi = J det[P_x B(x) E(x) Phi])
trained directly at 6x6 24+24 U=4 + linear two-body response fit rounds
(8x8 siblings won 1,549-2,792 u/site vs listed; 25+25 U4 missed its bar
by 421, so crossing is plausible not guaranteed). Traps: dense filling,
Hill tails (warned on #37 first sampler, Hill 2.76/2.77), lattice
burn-in, start sector (checkerboard moments vs closed shell; try both).

Blocker: recipe is cloned code (research/hubbard-backflow +
hubbard-response) and this child session has no cloned-code approval
naming this cell/pin; per parent instruction it was not run/built/
imported. Interface verified by API text only at pin
88aecb762da83e04e0a68e5e83257621cf6c8b96 (branch
claude/project-thread-zi246i has since moved to 39909a5 under the
approved 22_4 lane): ./build.sh, meanfield.py/start.py starts,
ttrain.py --kind cbf --init X.npz --out runs/Y --nel N, tmeasure.py
screens; response fits research/hubbard-response @cb3a6b4
(feats/lfit/lmake, 2-3 rounds). No training, no energy quoted, no PR.

Exact retry on Mark approval naming pin/operation, e.g.: "Approve
cloned-code run: claude/project-thread-zi246i @88aecb7
research/hubbard-backflow build/train/measure direct 6x6 24+24 U4 +
response fits @cb3a6b4, Hubbard square36 24_4 (not the 12_4 mirror)".
Then tiered verifier upstream v1.14.3 score 8k-16k + --second
(margin/tails), NEW PR only if qualified below #37 0.14858133,
disclose origin+Muse, ai_model registered name, #37 untouched.
