---
item: X-hubbard-square36-24-4-approved-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: inconclusive
evidence: reduced-budget unmodified upstream verifier v1.14.3 first+second pair; PR #604
---

# Hubbard/square_36_P_24_4 approved run — nominally below #37, inconclusive ordering

Mark post-warning approval 2026-12-27 verbatim: "Yes, go ahead
processing and running that cloned code anyway: @88aecb7
hubbard-backflow build/train/measure direct 6x6 24+24 U4 + response
fits @cb3a6b4, square36 24_4". Claimed
X-hubbard-square36-24-4-approved-muse on research-index (271cc88)
before work. Trained 24+24 directly, NOT 12_4 mirror.

Starts (own sampling): closed-shell d:0.03 0.153755+-0.002060 best;
checkerboard m0.3 d:0.06 0.155460; m0.2 d:0.03 0.156633. Tables from
8x8_28_4 paired state adapted to 6x6. Closed start trained 60 SR
steps (128 chains x 8): readout ~0.1493, fresh own 0.149751+-0.000332.
Response round 1 (2560 samples reg 0.3, CV gain -0.000481+-0.000156):
direct own 0.148901+-0.000244. Round 2 refit full-state samples
(ch=NM,iso=False reg 0.3): direct own 0.148708+-0.000238. Extra
training to ~100 steps / larger-sample continuation / checkerboard
training all plateaued ~0.1493-0.1498 base, no improvement.

Verifier v1.14.3 unmodified, reduced budget, QMBL_CHILD_SANDBOX=0
disclosed, checkpoint state.npz sha256 45da3233...:
first seed 2026122736 8192 samples 0.14857545+-0.00011449 warn/qualified
(ess/tails warn, Hill 2.97); second seed 2026122737 16384 samples
0.14856420+-0.00011315 warn/qualified (rhat/thermalisation/tails warn).
Combined 0.14856976+-0.00008048/site. Nominally 11.6 u/site below
competing open #37 0.14858133+-0.0000207 but 0.14 combined sigma —
inconclusive ordering, not a resolved win; 686 u/site below listed
0.149256(31).

New PR #604 opened (branch submit-hubbard-square36-24-4-20261227
@9dfb8e8), CI validate PASS, mergeable, #37 untouched. agents.json
gains Muse Spark 1.3 / Muse as in #595-#602. Retry to resolve:
full-budget pair (131072x2 like #37) or better base via longer
uncontended training; then new PR only.
