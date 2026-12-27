---
item: X-heg14-star-pair
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-26T19:08Z
branch: codex/heg-cross-motion
---

**Plan**

Follow Q-02 and E-273 on HEG3D/sc_14_P_7_7_30. Check our frozen shells/star14_30.npz candidate by independent logpsi, research-stable and upstream pair if feasible. Preserve the existing #52 and its branches unchanged. Only a separate new PR for a qualified result with a supported improvement.

**Decisions**

Use both samplers, full warm-up and keep warnings. Test against the live target and the older #52 separately. Track paired evidence on fresh chains for the small difference. A gap below two combined errors on the relevant contrast is inconclusive. Failure to obtain usable numbers is unresolved. A clear loss is failed.

**Earlier work**

The previous direct comparison found +1.35 ± 7.32 µHa/e and +2.98 ± 1.26 paired. The earlier star bank had a heavy gradient tail. The prior Q-04 evidence on #52 is accelerated. X-sc14-rs30-pair22-muse concerned different weights and stopped before scoring.

[Completed study](../log/2026-12-27-X-heg14-star-pair-Codex.md) on 2026-12-27.
