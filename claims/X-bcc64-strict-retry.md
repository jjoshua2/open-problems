---
item: X-bcc64-strict-retry
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T20:44Z
branch: bcc64-strict-retry
index_commit: 895c7b4f912fc3949f4db0e4b8ae5c89a46623d6
system: HEG3D/bcc_64_P_64_0_80
method: Fresh ordered and uniform chains in strict double, frozen E-436 parent, order-dependent moves and fourth round separately
prior: E-436, X-rounds-float-audit, X-light-audit-431-muse, F-178 and F-179 concern different states
baseline: PR 431 checkpoint 11ca6f79 at feb32fbd, -9441.76 +/- 0.12 vs -9408.60 +/- 0.10 listed, microHa/e
change: Redo the discarded directions from zero with the sampler repaired in b51bd649. Fix the order polynomial and compare against frozen and matched parent controls
gate: Require packaged x64 agreement, start consistency and an independent paired gain over the parent above 0.05 microHa/e and 3 chain SE before declaring a lead. Keep tail and kinetic checks
budget: Up to 16384 fit rows on a common bank, 32768 held-out positions for screening and up to 131072 new measurements for confirmation if warranted. Stop on invalid numerics or failed control
---

The previous audit covered binaries. This retry measures the trial states with fresh chains.
The #159 refit used another state. Leave #431 and its balanced counterpart frozen.

**December 29, 21:36 UTC.** The isolated fourth round reduced the raw held-out
energy by 0.1125 ± 0.0420 µHa/e, below three chain SE. The signed diagnostic
gave 0.0957 ± 0.0193. Freeze fourth.npz SHA-256
`f4d7134bcd7d4e448fd8356d7ba6a77ec58dce7d50e103230312ab6bc58ad56d`.
Confirm on seed 8064202 with 32 ordered and 32 uniform chains, same warm-up,
256 measurements each. Draw from the trial and reweight back to #431.
Require the original gate on the fresh raw comparison alone. Show each
start, the kinetic check, tails and modes. A sign or normalization issue,
failed diagnostic or disagreement leaves this a screen. No retraining.

[Completed comparison](../log/2026-12-29-X-bcc64-strict-retry-Codex.md)
and [frozen weights and replay](../audit/bcc64/README.md). The fourth
round cleared the paired research gate. Keep the linear order step parked
and the entry branches unchanged. A full absolute check is still open.
