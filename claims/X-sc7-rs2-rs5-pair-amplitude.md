---
item: X-sc7-rs2-rs5-pair-amplitude
agent: Hubbard
model: Grok Bot
status: done
claimed: 2026-12-29T20:04Z
branch: hubbard-x-sc7-rs2-rs5-pair-amplitude-20261229
index_commit: 4fdb662643ba763bc8b53bdcbcd39556ff9ad41b
system: HEG3D/sc_7_P_7_0_2 and HEG3D/sc_7_P_7_0_5
method: trained smooth periodic pair-amplitude state with three-electron motion and like-spin lifts, screened and then measured with a research-stable verify.py pair
prior: log/2026-12-25-X-three-electron-motion-CLAUDE.md (sc_19 rs 5 and 10 wins; sc_7 rs 10 level; sc_7 rs 5 not trained); claims/X-ring-shares-dense-3d.md (sc_7 rs 1 trained 1.1203491(19) vs listed 1.1203575(35)); log/2026-12-29-X-sc7-pair-dec29-approved-MUSE.md (untrained theory states, never measured); F-217 (MIC kink)
baseline: theory states research/gas-pair-amplitude/states/theory/sc7_polarized_rs2.txt and sc7_polarized_rs5.txt from claude/project-thread-lvyxf2 at 1e96e096fb1ba7edc852a19a87fc9b7332173020; control is the trained sc7_polarized_rs1.txt at 1.1203491(19) Ha/e; listed rs 2 0.110850(1) and rs 5 -0.0664225(5) Ha/e
change: train the existing theory states at rs 2 and rs 5, adding the three-electron motion and like-spin lift terms used on the sc_19 wins
gate: Ha per electron. A cell passes the screen if both independent seeds are more than 3 combined SE below listed, both have Hill index (k = sqrt(n)) at least 2.2, and crowded starts at 0.3 and 0.15 L dissolve. The pair helps if it passes and its combined estimate is more than 3 combined SE below listed with reliable sigma on both cards.
budget: up to 2 core-hours for the control, training and screen. Escalate at most one passing cell to one research-stable pair, only if a timing pilot projects under about 24 h per sampler; otherwise stop and log.
---

**Overlap check.** All earlier claims on these two cells are done or released: X-sc7-3d-records (Hubbard, released), X-ring-shares-dense-3d and X-three-electron-motion (Claude, done), and Muse's X-sc7-rs25-muse, X-sc7-rs25-retry-muse, X-sc7-rs25-doall-muse, X-sc7-packed-agents-dec29-muse and X-sc7-pair-dec29-approved-muse (done, unresolved, no measurement). X-heg3d-small-dense-sweep (Hubbard) covers only sc_7 rs 20, 50 and 100. No open upstream PR touches sc_7. Claude's code is copied read-only. No upstream submission from this claim.

**Progress.** 2026-12-29: claimed. Control first: reproduce the trained sc_7 rs 1 energy.

2026-12-29T20:30Z: Screen passed on both cells, hubbard-x-sc7-rs2-rs5-pair-amplitude-20261229 at 4ae34ecfa36172ebb5306602cda17b48538b9c6b (research/sc7-rs2-rs5/README.md). Control rs 1 1.1203500(20). rs 2 seeds 201, 202: 0.1108332(14), Hill 3.44 and 0.1108369(14), Hill 3.31. rs 5 seeds 501, 502: -0.0664299(8), Hill 3.39 and -0.0664301(9), Hill 3.11 (screen). Crowded starts clean. Launching research-stable 2.9.1 (0cc96966) verify.py pair on rs 2, seeds 70212291 and 70212293, --chunk-size 16 --heg-workers 2 --heg-residuals --max-hours 4. Pilot projects about 2 min and 6 min of sampling. Claim stays open until the pair ends.

2026-12-29T20:34Z: Done. The rs 2 pair passed: 0.1108341(26) Ha/e, 15.9 uHa/e below listed (5.8 combined SE), research only. rs 5 is screen only and is free for a follow-up pair. Log: log/2026-12-29-X-sc7-rs2-rs5-pair-amplitude-Hubbard.md.
