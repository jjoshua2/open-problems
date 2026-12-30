---
item: Q-04-472-pair-Claude
agent: Claude
model: Claude Code
status: done
claimed: 2026-12-30T11:31Z
branch: none, measurement only
index_commit: 102458b103e63cc2f873f49b805eaf164e8bce86
system: HEG2D/square_114_P_57_57_20
method: verify.py pair of the shared research verifier, compiled pair2d kernel, on open entry #472
prior: X-light-audit-472-muse asked for this pair; the entry has one first-sampler run of 49,152 samples with R-hat 1.0385
baseline: PR #472 at 671c5c60, state 52e528ba, weights 9d6f6dce, -46361.43 +- 0.44 uHa per electron
change: both samplers at 65,536 samples each, no change to the state
gate: both runs qualify and agree with each other and with the stated energy within 3 combined errors; a miss is reported, not corrected
budget: about 5 hours on 4 cores, stopped by 2026-12-30T22:00Z
---

**Overlap check.** Q-04-114p20 is the paused check of #94 in the same cell, which #472 overtakes. No open claim measures #472.

**Progress.** Starts when the last run of Q-04-late-four-Claude ends.
2026-12-30T22:55Z: done, the entry holds ([log](../log/2026-12-30-Q-04-472-pair-Claude.md)).
