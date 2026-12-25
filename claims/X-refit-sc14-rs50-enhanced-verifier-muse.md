---
item: X-refit-sc14-rs50-enhanced-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25
branch: muse-heg3d-sc14-rs50-enhanced-verifier-20261225
---

**Plan:** Enhanced refit of HEG3D/sc_14_P_7_7_50 (listed variational -14626.31 uHa/e; packaged beyond-modes state verifier reduced -14608.58+-2.99, PR #223 withdrawn). Add smooth periodic spin-resolved capped crowding 0.5*tanh(w_i/0.5), w_i from exp(-a*q), q=sum_a (1-cos(2pi d_a/L))/2 (no MIC kink, no bare exp(-r_MIC/W)), plus smooth spin-resolved pair Gaussians exp(-a*q); train only new params by SR, own sampler training only. **Submission energy only from official verifier** op_verify.py score + score --second (approved verifier main 83528b6 + PR10 4aaaf93 + PR8 088e4d2); no own-sampler energy in any entry. Grepped all claim contents: prior sc14 rs50 claims done (O-35, X-refit-sc14-rs50-muse, X-refit-sc14-rs50-verifier-muse, firm/improve-223), no open overlap; BACKLOG/FAILED/OVERTAKEN/UNTRIED/library INDEX text-searched; library/lib.py not run (cloned-content execution-risk), INDEX replicated.

**Success:** verifier score+second qualified, pooled >3 combined SE below listed, gates pass, submit own PR CI pass quoting verifier energy. **Inconclusive:** measured inside bars/below gate/unqualified. **Failed:** resolved above listed. **Unresolved:** blocked/no usable number.
