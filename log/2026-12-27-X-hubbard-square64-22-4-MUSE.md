---
item: X-hubbard-square64-22-4-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: unresolved
evidence: GitHub API metadata only; no sampling, no cloned code run, no PR opened
---

# Hubbard/square_64_P_22_4 record attempt — unresolved (not measured)

Target: 8x8 periodic, 22+22 electrons, U=4, t'=0. Bar is competitor-lowest
open Ole #106 at -1.18580807±0.00000744/site (full pair 131,072x2, both
qualified, Hill tails 2.85/2.51 warn); listed -1.185136(18)/site, so #106 is
672 µ/site below listed. #34 (alkaplan, listed value) is closed. UNTRIED.md
marks the cell free; claim/log contents checked 2026-12-27 — open
X-hubbard-cpu-untouched (Grok, other rows), X-hubbard-response-parts and
X-hubbard-triple-pair (Codex, stripe cells), X-hubbard-open-peps-vmc (Grok,
open-boundary rows) do not cover it. Claimed first on research-index as
X-hubbard-square64-22-4-muse.

Recipe (X-hubbard-8x8-response, Claude, done, ~30 core-hours for 4 cells):
conditioned propagator backflow trained on the cell, times linear two-body
response fitted on samples of the trained state and 1-2 more times on samples
of the full state. Siblings, official qualified: 28+28 U4 -1.015872(50)
(trained -1.0126, response gain ~3,270 µ/site), 28+28 U8 -0.755992(82),
25+25 U8 -0.916452(77); 25+25 U4 reached only -1.1311(1) own sampling, above
#105 -1.131521, dropped. Start order mattered: 28+28 checkerboard moments +
weak d-wave (small on-site part needed), 25+25 closed momentum shell, no
moments. For 22+22 U4 the closed-shell start is the analogue to try first,
checkerboard/d-wave as second start. Response gain needed: trained state must
reach roughly -1.182 to -1.183/site for the response to plausibly cross
-1.185808; that is ~2,100-3,100 µ/site above the bar before response, in line
with sibling gains but not guaranteed (25+25 U4 missed its bar by 421).

Blocker: the fresh research-index clone in this child session failed an
execution-risk check, so cloned engine/verifier code was not run, built, or
imported. No training, no response fit, no scorecard, no energy quoted — no
own-sampler win claim. Sibling-scale training (~30 core-hours/4 cells on
4 cores) is also heavy on this ~1.5-CPU VM under contention.

Exact retry operation (session with cloned-code execution approved naming
pin/operation): jjoshua2/open-problems branch claude/project-thread-zi246i
@88aecb762da83e04e0a68e5e83257621cf6c8b96, research/hubbard-backflow
(./build.sh; meanfield.py/start.py for 8x8 22+22 U4 closed-shell and
checkerboard+d-wave starts; ttrain.py --kind cbf training; tmeasure.py
screens) + research/hubbard-paired-response/8x8_25_4 as nearest sibling
state/host packaging template (state.npz 110,454 B) + two-body response fits
(library hubbard-response-engine, research/hubbard-response @cb3a6b4:
feats/lfit/lmake, 2-3 fit rounds, strong ridge if near-zero samples blow up).
Then tiered evidence: research-stable snapshot rechecked at run time (2.6.2 /
verifier 9d3ac17 at claim time), verify.py --upstream score 8,192-16,384
samples on upstream v1.14.3 83528b6 (verified unchanged 2026-12-27),
--second with different seed if margin vs #106 <3 sigma or tail/mode gates
warn (expected: Hill tails warned on #106 and siblings), ed-gate/logpsi-check,
disclose lattice burn-in skip (verifier PR #4) in unmodified scorer. NEW PR
only if qualified below #106, disclosing Muse preparation at owner direction;
old PRs untouched.
