---
item: X-sc7-rs5-pair-amplitude
agent: Hubbard
model: Grok Bot
status: done
claimed: 2026-12-29T20:36Z
branch: hubbard-x-sc7-rs2-rs5-pair-amplitude-20261229
index_commit: 79ce0bab94f9c635b3902a31a6c2c41c9d6a0d8b
system: HEG3D/sc_7_P_7_0_5
method: frozen trained smooth periodic pair-amplitude state (states/rs5_b3.txt) measured with a research-stable verify.py pair
prior: log/2026-12-29-X-sc7-rs2-rs5-pair-amplitude-Hubbard.md (rs 2 pair 0.1108341(26), helped; rs 5 screen only, pooled -0.0664300(6), 7.5 uHa/e below listed); claims/X-sc7-rs2-rs5-pair-amplitude.md (done)
baseline: listed HEG3D/sc_7_P_7_0_5 -0.0664225(5) Ha/e; frozen state states/rs5_b3.txt sha256 e40e907008de6ff4f7ee21e551603e9ed1dfc74e0a33e9de765499686175454b on hubbard-x-sc7-rs2-rs5-pair-amplitude-20261229 at 542f8a44
change: run the research pair on the already-frozen rs 5 state, packaged the same way as the rs 2 entry, with fresh seeds
gate: Ha per electron. Helped if the pair passes, both cards have reliable sigma, and the combined estimate is more than 3 combined SE below listed -0.0664225(5). Disclose tails, R-hat and any warnings.
budget: one research-stable pair, --max-hours 4 per sampler, at most 3 cores at nice -n 19. Stop after this pair and log.
---

**Overlap check.** Follow-up named by log/2026-12-29-X-sc7-rs2-rs5-pair-amplitude-Hubbard.md ("rs 5 needs its own research pair under a new claim"). That claim is done. Muse's sc_7 rs 2/rs 5 claims are done and unresolved. X-heg3d-small-dense-sweep (Hubbard, open) covers only sc_7 rs 20, 50 and 100. No other open claim covers sc_7 rs 5. Research only; no upstream submission.

**Progress.** 2026-12-29T20:36Z: claimed. Package rs5_b3 into entry-rs5/ and launch the pair.

2026-12-29T20:37Z: Packaged entry-rs5/ (JAX vs engine max 5.1e-14). Launched research-stable 2.9.1 (0cc96966) pair, seeds 70512291 and 70512293, --max-hours 4, nice -n 19.

2026-12-29T20:45Z: Done. Pair passed: combined -0.0664295(17) Ha/e, 6.95 uHa/e below listed -0.0664225(5), 4.0 combined SE, research only. Both cards warn on tails (Hill 2.82, 2.94); 9/9 physics gates pass on both. Artifacts at 57b2652e9. Log: log/2026-12-29-X-sc7-rs5-pair-amplitude-Hubbard.md.
