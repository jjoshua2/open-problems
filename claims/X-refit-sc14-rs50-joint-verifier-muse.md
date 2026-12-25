---
item: X-refit-sc14-rs50-joint-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: open
claimed: 2026-12-25
branch: muse-heg3d-sc14-rs50-joint-verifier-20261225
---

**Plan:** Joint refit retry of HEG3D/sc_14_P_7_7_50 (listed variational
-14626.31 uHa/e). Prior lanes: packaged beyond-modes state verifier reduced
-14608.58+-2.99 (PR #223 withdrawn); extra-only smooth periodic
spin-resolved capped crowding + pair Gaussians verifier reduced
-14614.78+-3.12, still 11.5 above listed, log suggested joint refit of
base+extra with larger banks. This lane: seed from that enhanced state
(params as data), SR-refit base+extra jointly (or a large subset) with
larger fresh banks, own sampler for training only. No MIC kink terms
(smooth periodic q only). **Submission energy only from official verifier**
op_verify.py score + score --second (approved verifier main 83528b6 +
PR10 4aaaf93 + PR8 088e4d2); no own-sampler energy in any entry.
Grepped claim contents via research-index tree/API: prior sc14 rs50
claims done, no open overlap; BACKLOG/FAILED/OVERTAKEN/library INDEX
text-searched; library/lib.py not run (cloned-content execution-risk),
INDEX search replicated.

**Success:** verifier score+second qualified, pooled >3 combined SE below
listed, gates pass, submit own PR CI pass quoting verifier energy.
**Inconclusive:** measured inside bars/below gate/unqualified.
**Failed:** resolved above listed. **Unresolved:** blocked/no usable number.
