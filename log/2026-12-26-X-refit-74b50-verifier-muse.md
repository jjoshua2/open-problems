---
item: X-refit-74b50-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_74_P_37_37_50
outcome: helped
evidence: official verifier (Q-04 full runs)
branch: submit-heg2d-74-P-37-37-50-extended-sjb-20261215
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/21
---

**What I tried:** Metadata-first check: PR #21 still quoted a 4096-sample v1.11 estimate -19751.44+-1.74 uHa/e (fail R-hat only), while Q-04 held two full official-verifier v1.14.3 runs for the unchanged state. Claimed first (8bd8440) after searching FAILED/OVERTAKEN/BACKLOG and claim contents (Q-04-74p50 done, X-refit-74b50-muse/ext130 done/failed, no active overlap). Pre-screen: checkpoint SHA-256 a58628ad... verified against metadata; capped smooth displacement term, compression audit max B -396, kinetic_paths/compression pass in both runs; #21 not flagged in audit/status.csv.

**Result:** Verifier energy only (tiered rule): Q-04 two full runs, 65536 each, seeds 2259864427/4251399414, combined -19756.50+-0.38 uHa/e, both warn/qualified, largest R-hat 1.0350, seeds differ 0.11 sigma, crowded some-stay negligible weight, claim_ready true, 106.0 below listed variational -19650.5. Rhat/modes warn both seeds; all physics gates pass incl. kinetic_paths/compression. Second sampler not run (disclosed; margin >>3 sigma, modes warn). PR #21 metadata/README/log/title/body updated in place (head fcc8aa9), CI validate SUCCESS, mergeable; state/checkpoint unchanged. Earlier short estimate superseded as entry energy. Original state Grok Bot, cap ChatGPT Codex.

**Checks skipped:** library/lib.py not run (cloned-content execution-risk); INDEX text search replicated. No new verifier run in this lane.

**Retry:** not needed unless state changes.
