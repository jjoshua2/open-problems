---
item: X-refit-21p40-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: helped
date: 2026-12-25
---

# 21P/rs40 verifier-tier confirmation: PR #39 updated with qualified verifier energy

Cell HEG2D/square_21_P_21_0_40, listed patunz -24462.73 uHa/e. Claimed
first on research-index (2245756) after grepping claim contents (prior
21p40 claims done; Q-04 verified the earlier Grok state, not the Dec 24
Muse refit); open PR search returned only #39. library/lib.py not run
(cloned content not executed); INDEX text search replicated. Avoided
sc14 rs50 (saturated).

Pre-screen (tiered rule): smooth cutoffs ((r-Lc)^3 pair/backflow,
(1-r^2/Lc^2)^3 three-body, cos shells, per-electron capped
0.5*tanh(w_i/0.5) crowding; no MIC kink), squeeze/crowded gates from the
refit lane pass, cusp 1/3.

Official verifier only for entry energy (main 83528b6 + PR10 4aaaf93 +
PR8 088e4d2): op_verify.py score seed 1, reduced 16,384 samples,
checkpoint sha256 c66b5f4b... (matches #39 metadata):
**-24498.82 +- 1.08 uHa/e, status warn, qualified True**, 36.1 below
listed. Gates: chains/sigma_agreement/thermalisation/tails Hill 4.22/
acceptance pass; rhat warn 1.0432, ess warn bulk 6590, modes warn.
All physics gates pass incl. kinetic_paths/compression.
Modes warned, so score --second seed 1, reduced 8,192:
-24497.40 +- 1.58 uHa/e, status fail/qualified False (rhat fail,
ess/modes warn; physics pass), agrees within 0.7 combined SE.
First-sampler 8,192 run: -24498.15 +- 1.56, status fail (rhat 1.0820),
disclosed. Own sampler -24499.26 +- 0.61 consistent, not entry energy.
Ext49 candidate not verifier-scored (prior paired gain inconclusive).

PR #39 updated in place (metadata/README/log/title/body, head c81b53e).
Workspace qmbl-refit-21p40-verifier-muse/.
