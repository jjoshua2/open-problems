---
item: X-hchain-adaptive-cuts
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: idea
core_hours: unknown
gain: 2.387317 µHa/atom vs matched recompressed control
date: 2026-12-26
system: Open H102 STO-6G chain at one bohr
outcome: mixed
evidence: research only
branch: research/hchain-transfer-14
commit: 381c76093e6527cec7c0016fcc4420e0bb4aa5ba
pr:
---

The [bond-dependent compression test](https://github.com/jjoshua2/open-problems/blob/381c76093e6527cec7c0016fcc4420e0bb4aa5ba/research/hchain-256/COMPRESSION.md) started all arms at the same P200. Neither initial adaptive schedule beat a flat request of 90 on both energy and projected storage. The equal squared-rank budget used 1.33% more coefficients. The smaller budget cost another 1.02 µHa/atom. An initial rank assertion revealed extra sectors in block2, so the audit now records actual ranks.

An exploratory 97% budget gained 5.127 µHa/atom with 1.11% fewer projected coefficients before fitting. One sweep expanded storage. Reapplying the schedules left a gain of 2.387 µHa/atom with 0.61% fewer coefficients, at peak 106 versus 93. The normalized adaptive state is 1.464 µHa/atom below the older submitted solver estimate. The historical comparison is uncontrolled. The compressed archive passed a fresh energy, spin and 1024-draw check. A first measurement from the profile subdirectory lacked its integral cache, fixed by using the original work directory.

Test the adjusted schedule on a different spacing. No change to the historical entry or scorer.
