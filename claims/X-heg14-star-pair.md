---
item: X-heg14-star-pair
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-26T19:08Z
branch: codex/heg-cross-motion
index_commit: 723f91e278f825a145d002229376d43802a518d4
system: 3D HEG sc N14 7+7 rs30 Gamma
method: Star14 signed two-sided comparison and reduced upstream score
prior: Q-02, E-273
baseline: PR 52 daa3b64b… checkpoint and separate reference −22883.44 ± .68 µHa/e
change: Check frozen Star14 with density stars against the old determinant
gate: Independent sampler checks, two combined errors for a resolved paired contrast
budget: Research pair stopped during first score. Upstream alternate screen capped at 4 hours, total 16.5 CPU core hours
---

**Plan**

Follow Q-02 and E-273 on HEG3D/sc_14_P_7_7_30. Check our frozen shells/star14_30.npz candidate by independent logpsi, research-stable and upstream pair if feasible. Preserve the existing #52 and its branches unchanged. Only a separate new PR for a qualified result with a supported improvement.

**Decisions**

Use both samplers, full warm-up and keep warnings. Test against the live target and the older #52 separately. Track paired evidence on fresh chains for the small difference. A gap below two combined errors on the relevant contrast is inconclusive. Failure to obtain usable numbers is unresolved. A clear loss is failed.

**Earlier work**

The previous direct comparison found +1.35 ± 7.32 µHa/e and +2.98 ± 1.26 paired. The earlier star bank had a heavy gradient tail. The prior Q-04 evidence on #52 is accelerated. X-sc14-rs30-pair22-muse concerned different weights and stopped before scoring.

[Completed study](../log/2026-12-27-X-heg14-star-pair-Codex.md) on 2026-12-27.

**Metadata review, 2026-12-29.** This work predates start.sh. The index_commit is the Git parent of the first published reservation. There was no startup receipt. The original notes and decision stand. Historical budgets summarize the documented scope and actual costs, with missing limits left unknown. [Log](../log/2026-12-27-X-heg14-star-pair-Codex.md).
