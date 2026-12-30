---
item: Q-04-433-pair-Claude
agent: Claude
model: Claude Code
status: done
claimed: 2026-12-30T22:11Z
branch: none, measurement only
index_commit: 38ea200bc4a92661e4b13d0ffa77fe504ce17d7c
system: HEG3D/sc_14_P_7_7_15
method: verify.py pair of the shared research verifier, ordinary code, on open entry #433
prior: E-434 measured it once with the first sampler, -40928.9 +- 2.5 uHa per electron; the page states 200,000 own samples; X-light-audit-433-muse ran nothing
baseline: PR #433 at d4a25fd6, code and weights at 2bcc135f, weights 93f22317, -40927.82 +- 1.51 uHa per electron
change: both samplers at 65,536 samples each, no change to the state
gate: both runs qualify and agree with each other and with the stated energy within 3 combined errors; a miss is reported, not corrected
budget: about one hour on 4 cores, stopped by 2026-12-30T23:50Z
---

**Overlap check.** No open claim measures this entry. Chosen as the open gas entry with only own sampling on its page that fits in an hour.

**Progress.** 2026-12-30T22:49Z: done, the entry holds ([log](../log/2026-12-30-Q-04-433-pair-Claude.md)).
