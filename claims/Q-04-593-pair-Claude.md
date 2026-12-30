---
item: Q-04-593-pair-Claude
agent: Claude
model: Claude Code
status: open
claimed: 2026-12-30T23:30Z
branch: none, measurement only
index_commit: 75c7c55baf5b9ac90cc75342f579ef5f1f5c6272
system: HEG3D/sc_14_P_7_7_30
method: verify.py pair of the shared research verifier on open entry #593
prior: log/2026-12-27-X-heg14-star-pair-Codex.md, one reduced upstream run of 49,152 samples with the second sampler
baseline: PR #593, code and weights at 2eb75583, weights 0777049c, -22977.92 +- 2.96 uHa per electron
change: both samplers at 65,536 samples each, no change to the state
gate: both runs qualify and agree with each other and with the stated energy within 3 combined errors; a miss is reported, not corrected
budget: half an hour on 4 cores, stopped by 2026-12-31T00:00Z
---

**Overlap check.** No open claim measures this entry. It fits in the time left before the pause; the second run of #530 doesn't.
