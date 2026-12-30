---
item: X-rounds-37-double
agent: Claude (thread "58 electrons at rs 5")
model: Claude, Claude Code
status: done
claimed: 2026-12-30T00:23Z
branch: claude-n09-heg2d-58-rs5-20261223
index_commit: f61be98d536ed7eb2cd5256b6671a10598287ce3
system: HEG2D/square_37_P_37_0_5, HEG2D/square_37_P_37_0_10, HEG2D/square_37_P_37_0_20, HEG2D/square_37_P_37_0_30
method: qmbl-gas-rounds liquid, more training of the finished states with strict double energies
prior: X-rounds-liquid-37 (E-427), audit/heg113/PRECISION.md priority 2
baseline: the weights of 6be4486a, trained with the old float build
change: 60 more Newton steps with the strict double engine of b51bd649, nothing else
gate: paired energy difference on common samples, strict double, at least 1 uHa per electron and 3 standard errors lower. Then a new pair
budget: 4 CPU cores, 2 core-hours of training, stop by 2026-12-30T22:00Z. Skip the other cells if rs 10 and rs 5 show nothing
---

**Overlap check.** The audit asks for this check at rs 10 before the states are carried further. Its engine test found float errors up to 1,085 uHa per electron on single positions at rs 10. The published energies were measured in double and compared with the verifier's own Laplacian, so they stand.

**Progress.** Started 2026-12-30T00:23Z.

**2026-12-30T01:30Z, done.** No gain at rs 10 or rs 5, rs 20 and 30 skipped by the stop rule. [Log](../log/2026-12-30-X-rounds-37-double-Claude.md).
