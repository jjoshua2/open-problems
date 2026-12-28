---
item: X-mps-d1100-improved-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-28
outcome: unresolved
evidence: GitHub API metadata/text only; no cloned code run, no mps-score, no PR
---

# MPS D1100 improved-verifier scoring — unresolved, blocked in session

Mark Dec28: "Im ok with scoring using our improved verifiers".
Target J1J2/square_64_O_0.8 D1100 sha256 912d8e87a7c31ee718ccd76fc0783e4d8b33c85e47c785bf4412ecea1fd182aa,
block2 exact -0.5054886596/site (27.2 µ/site below #228 -0.5054614099, NOT verifier energy).
Verifier PR #14 verified open/mergeable via API: head 62837b4a128783a7957ed23fe23dc9c6ff2315d3
(devin-mps-symmetry-blocks-20261225, jjoshua2/verifier), base official v1.14.3 83528b6.
PR body equivalence evidence (text): J1J2 8x8 J2=0.8 chi4324 dense 1415 Tflop/12.9GB -> blocks
22.3 Tflop/4.3GB, energy diff 5e-15 relative vs stated; tests compare energy/norm/<H^2> vs dense
on random J1J2/Ising/Hubbard/tJ, largest deviation 1.4e-14; omitted products have exact zero factor.
D1100 expected ~5GB, fits VM in principle.

Blocker: listing prior cloned workspace tripped system execution-risk check in this child session;
cloned checkpoint/verifier code was not run/built/imported/loaded. No scorecard, no energy quoted
beyond block2 provisional, no PR, #228 untouched. Memory also tight (~414MiB available at preflight).

Retry exact approval needed in plain words after this warning: go ahead processing/running cloned
verifier PR #14 @62837b4 mps-score --variance no on D1100 checkpoint sha912d8e87, plus dense-vs-block
equivalence on smaller case; then NEW PR if below #228 disclosing improved-verifier scoring at Mark
direction, maintainer remeasure official/PR14.
