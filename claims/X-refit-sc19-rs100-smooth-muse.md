---
item: X-refit-sc19-rs100-smooth-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25
branch: muse-heg3d-sc19-rs100-smooth-20261225
---

Plan: smooth-cusp refit HEG3D/sc_19_P_19_0_100 (listed -7717.605 uHa/e) after MIC audit closed #407 (cusp exp on MIC distance kink; crowding already smooth periodic). Replace cusp distance by smooth periodic r_eff=(L/pi)*sqrt(sum_a (1-cos(2pi d_a/L))/2), seed #407 params data only, SR refit own sampler training only. Submission energy only official verifier op_verify.py score + score --second (approved main 83528b6 + PR10 4aaaf93 + PR8 088e4d2); no own-sampler energy in entry. Grepped claims: X-sc19-polarized-pair-motion rs1/2/5/10 only, X-sc19-pol-low-density done, X-refit-sc19-rs100-muse done/closed #407, no smooth retry. BACKLOG/FAILED/OVERTAKEN/library INDEX text-searched; library/lib.py not run (cloned-content execution-risk), INDEX replicated.
Success: verifier qualified pooled below listed >3SE, submit CI pass. Inconclusive inside bars/unqualified. Failed resolved above. Unresolved blocked.

Outcome: failed (Muse Spark 1.3). Verifier -7691.72+-1.31 uHa/e reduced, 25.9 above listed, no submission. Log log/2026-12-25-X-refit-sc19-rs100-smooth-muse.md
