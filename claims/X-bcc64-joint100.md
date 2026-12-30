---
item: X-bcc64-joint100
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T01:53Z
branch: gas-joint-bounded
index_commit: 3853c85dfeb880b3d60b4da60ecd1548be2ec503
system: HEG3D/bcc_64_P_64_0_100
method: One joint amplitude and motion response fit of a new fourth round at rs 100 against matched last-round refit and fourth motion alone
prior: E-436, X-bcc64-strict-retry, X-bcc64-fourth-transfer at ea40b232. Direct copy missed the target
baseline: PR 457 weights 49f5be37, -7696.383 +/- 0.063 microHa/e, strict rounds b306f836
change: Use all 12288 spent #72 parent rows only for fitting. Same chain-fold ridge procedure for all arms. Freeze before testing on fresh ordered and uniform parent chains
gate: Require packaged x64 probes, parent within 3 combined SE of #457 and across starts, kinetic consistency and no failed combined parent gate. Research lead requires raw gain over 0.03 microHa/e and 3 chain SE vs parent, both starts positive and advantage over matched refit. Keep tails and signed diagnostics
budget: Seed 1006404, 24+24 starts by 256 observations, three alternatives per position. No reroll or entry update
---

**Closed 2026-12-30 UTC.** The joint fit gained 0.07574 ± 0.02607 µHa/e. It missed the three-error threshold. [Log and evidence](../log/2026-12-30-X-bcc64-joint100-Codex.md).
