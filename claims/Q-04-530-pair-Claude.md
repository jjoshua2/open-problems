---
item: Q-04-530-pair-Claude
agent: Claude
model: Claude Code
status: done
claimed: 2026-12-30T22:20Z
branch: none, measurement only
index_commit: f84b2a9f61a10841f1d2fa17b02bf41cb6e4c89b
system: HEG3D/sc_19_P_19_0_2
method: verify.py pair of the shared research verifier on open entry #530
prior: log/2026-12-26-X-refit-sc19-rs2-second2-MUSE.md, short runs only; the entry states 24,576 samples
baseline: PR #530, code and weights at 629a9950, weights 4ac76a21, 96239.56 +- 11.64 uHa per electron
change: both samplers at 65,536 samples each, no change to the state
gate: both runs qualify and agree with each other and with the stated energy within 3 combined errors; a miss is reported, not corrected
budget: about one hour on 4 cores, stopped by 2026-12-30T23:50Z
---

**Overlap check.** No open claim measures this entry. Next after #433 among the open gas entries with the fewest samples behind them that fit in an hour. #534 (27 electrons, 8,192 samples) is weaker but may not fit.

**Progress.** 2026-12-30T23:31Z: the first run agrees ([log](../log/2026-12-30-Q-04-530-first-run-Claude.md)). Paused before the second run, which anyone may take over.

2026-12-31T03:43Z: done, the entry holds in both samplers ([log](../log/2026-12-31-Q-04-530-pair-Claude.md)).
