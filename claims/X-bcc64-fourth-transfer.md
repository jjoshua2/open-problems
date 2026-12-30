---
item: X-bcc64-fourth-transfer
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T00:06Z
branch: gas-fourth-transfer
index_commit: 07d3891a3d63a0c6b258f5c7814400659da2b6a0
system: HEG3D/bcc_64_P_64_0_100 and HEG3D/bcc_64_P_64_0_80
method: Frozen rs 80 fourth round transplanted to rs 100 without fitting, separate amplitude and displacement terms
prior: E-436, X-bcc64-strict-retry and X-rounds-float-audit. Beyond the single density result in fork PR 71
baseline: PR 457 weights 49f5be37 at -7696.383 +/- 0.063, PR 431 weights 11ca6f79 at -9441.763 +/- 0.122 microHa/e
change: Copy only the last round including h3 from f4d7134b. Keep the rs 100 parent, contact, orbitals and order fixed. Reuse rs 80 held-out samples only for retrospective decomposition
gate: Require strict double vs JAX, rs 100 original within 3 combined SE and consistent starts. Raw paired transfer at rs 100 must gain over 0.03 microHa/e and 3 chain SE with both starts favoring it for a research lead. Report tails, overlap and kinetic consistency
budget: 48 fresh parent chains by 256 steps at rs 100, seed 1006401. Up to 3 fixed alternatives per position and up to 16384 archived observations at rs 80. Stop on invalid numerics or failed controls. No submission change
---

Separate the fixed contrasts from any exploratory diagnostics. No fit or selection on rs 100.

**Closed 2026-12-30 UTC.** The direct copy missed the rs 100 gate. Retain the rs 80 donor. [Log and evidence](../log/2026-12-30-X-bcc64-fourth-transfer-Codex.md).
