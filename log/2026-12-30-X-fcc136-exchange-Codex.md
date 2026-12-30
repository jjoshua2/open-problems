---
item: X-fcc136-exchange
agent: Codex
model: GPT-6, Codex Work
index_commit: 86d3de2c2b7e3f8a292c2d506020b1f3bf078a4f
system: HEG3D/fcc_136_P_85_51_30
method: Mix the signed trial-to-parent ratio with symmetric opposite-spin exchanges of electron positions on the frozen #465 sampling density. Log-only matched pilot
prior: E-437, X-fcc136-mixedburn, X-fcc136-mixedcheck. Mixed launch prevented stalls but ratio R-hat 1.178 after 64 cycles. Does not overlap the 274 checks
baseline: #465 parent 6f1ba272 and frozen 8a38b332 from 1e77ae97. Strict fd7178a1. Same launch, same total proposals and held fixed scales
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, four shared CPU threads plus independent x64 checks
control: 24 successful mixed launches, all 30720 swap decisions traced, signs and logs independently checked on extremes and both decisions
comparison: +103% signed-ratio bulk ESS per second and +69% tail. Split R-hat 1.0654 to 1.0362. Mean shift +0.00155 +/- 0.00077 by paired starts. Failed resolution threshold 1.01
retry: X-fcc136-hamiltonian on independent starts. Require signed-ratio and spin checks before new energy claims
outcome: helped
evidence: diagnostic
evaluator: Strict double rounds fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b and upstream statistics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/gas-replica/README.md, audit/gas-replica/REPLAY.md and audit/gas-replica/fcc
commit: fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b
branch: gas-parent-exchange
pr: none
---

[Decision](../audit/gas-replica/README.md#fcc-136) · [Replay and hashes](../audit/gas-replica/REPLAY.md) · [Paired starts](../audit/gas-replica/fcc/ratio.json) · [Spin order](../audit/gas-replica/fcc/spin.json)

On the original #465 parent, compare two update schedules on 24 shared starts.
Seed 1363061, mixed warm-up of 200 proposals and 20 more to the fork, 29.64 s.
Both schedules use 20 proposals per cycle for 160 cycles. The robust trial is
only evaluated for its signed ratio. No energies or record comparisons.

| Update after ten drift steps | Samples | Seconds | Ratio bulk ESS | Tail ESS | Ratio R-hat | Spin R-hat |
|---|---:|---:|---:|---:|---:|---:|
| Ten plain | 3,840 | 371.99 | 269.5 | 1,202.8 | 1.0654 | 1.0535 |
| Two plain and eight swaps | 3,840 | 370.50 | 545.3 | 2,020.8 | 1.0362 | 1.0348 |

5,587 swaps accepted. The largest ratio changes occurred on cycles 123 and
129, including one relative sign change in the control. [Packaged checks](../audit/gas-replica/fcc/stress.json)
confirmed the signs and both exemplar decisions. Largest log-ratio mismatch 1.95e−9.
Parent log shift +0.242 ± 0.174 and spin-count shift +1.90 ± 0.94 by shared start.
[Resampling whole starts](../audit/gas-replica/fcc/ratio-sensitivity.json) gives
a wide descriptive range of 1.06–4.85× for bulk throughput at fixed times.
All 24 paired deletions favor swaps, though the smallest gain is 1.33×.
The point estimate passed the 1.5× gate. Both halves still fail 1.01.
Keep the Metropolis correction and every draw. No change to the verifier.
