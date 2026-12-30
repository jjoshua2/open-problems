---
item: X-fcc136-hamiltonian
agent: Codex
model: GPT-6, Codex Work
index_commit: d36d93ec2aa2e0b6e5e64df8b80a04bb5a03a61c
system: HEG3D/fcc_136_P_85_51_30
method: Matched signed ratio mixing on fresh starts. Replace 10 drift steps by one exact Metropolis-corrected Hamiltonian trajectory. Diagnostic only, separate from Claude's parent energy checks
prior: E-437, X-fcc136-exchange, X-fcc136-mixedcheck. No energy comparison
baseline: Parent #465 6f1ba272 with frozen robust 8a38b332, fd7178a1. Same mixed launch, then ten drift, two plain and eight swap proposals
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, four shared CPU threads plus x64 checks
control: Mixed launch succeeded, no low production observations. Maximum probe reversal discrepancy 4.04e-9. Packaged log ratios agreed to 2e-11
comparison: Ratio ESS per second 1.124x bulk and 0.858x tail. R-hat 1.01583 vs 1.01578. Shift -0.000372 +/- 0.000395 by paired starts. Missed 1.5x and 1.01
retry: Keep drift and exchanges for the long test. A new HMC trial needs a different trajectory or mass choice and an independent pilot
outcome: mixed
evidence: diagnostic
evaluator: Strict double rounds fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b and upstream statistics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/gas-replica/README.md, audit/gas-replica/REPLAY.md and audit/gas-replica/fcc/trajectory.json
commit: fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b
branch: gas-parent-exchange
pr: none
---

[Method and decision](../audit/gas-replica/README.md#momentum-driven-moves) · [Replay](../audit/gas-replica/REPLAY.md) · [Raw blocks](../audit/gas-replica/fcc) · [Report](../audit/gas-replica/fcc/trajectory.json)

Seed 1363062, 16 paired starts on #465 after a 200-move mixed launch
and one common cycle, 320 production cycles per arm on separate streams.
All runs retain the same frozen trial and full acceptance corrections.

| Attempt | Observations | Seconds | Bulk / tail ESS | Ratio R-hat by half |
|---|---:|---:|---|---|
| Calibration on old positions, seed 1363060 | 48 × 4 widths | 13.27 | Step 1.8 selected | No test draws |
| Common launch | 16 | 20.76 | Successful | No test draws |
| Ten drift, two plain, eight swaps | 5,120 | 468.07 | 927 / 2,222 | 1.014 / 1.049 |
| Ten leapfrog steps, two plain, eight swaps | 5,120 | 475.17 | 1,057 / 1,936 | 1.033 / 1.016 |

The HMC step accepted 71.5% of trajectories. Parent log and D shifts
were −0.044 ± 0.149 and −0.30 ± 0.69. All paired deletions missed 1.5×.
After overhead, the bulk advantage was only 1.09×. Keep the simpler
drift schedule for the longer experiment. No energy or entry change.
