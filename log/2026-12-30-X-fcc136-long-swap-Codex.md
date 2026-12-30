---
item: X-fcc136-long-swap
agent: Codex
model: GPT-6, Codex Work
index_commit: d048b8d030a70b3ee7f5f1b4925d5179e66abc20
system: HEG3D/fcc_136_P_85_51_30
method: Independent long signed-ratio confirmation on frozen #465. Stress opposed spin patterns at launch. Logs only, distinct from parent energy rechecks
prior: X-fcc136-exchange (2.03x bulk per second but ratio R-hat 1.036), X-fcc136-hamiltonian (both schedules near 1.016 at 320 cycles)
baseline: Frozen parent 6f1ba272 and robust trial 8a38b332 with strict fd7178a1. Keep baseline drift plus swaps. No ranking of candidate energies
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, eight shared CPU threads and independent x64 checks
control: D separated to +96..+129 versus -262..-248 before burn. All full and half R-hats below 1.01, no low retained starts. Signed extreme checks passed
comparison: Ratio R-hat 1.00273, both halves below 1.006. High minus low -0.000276 +/- 0.000271. Parent log R-hat 1.0010 and spin 1.0021
retry: More independent starts, same fixed schedule, fresh matched energies, kinetic, spin, ratio and influence diagnostics. Do not infer an energy from the mixing check
outcome: helped
evidence: diagnostic
evaluator: Strict double rounds fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b and upstream statistics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/gas-replica/README.md, audit/gas-replica/REPLAY.md and audit/gas-replica/fcc/long.json
commit: fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b
branch: gas-parent-exchange
pr: none
---

[Decision and recipe](../audit/gas-replica/README.md#long-confirmation-from-opposite-spin-patterns)
· [Replay](../audit/gas-replica/REPLAY.md) · [Report](../audit/gas-replica/fcc/long.json)
· [Stress check](../audit/gas-replica/fcc/long-stress.json)

Seed 1363063, #465 and the same frozen robust trial. Eight new independent
starts, no previous data. The 512 initialization attempts per start change
labels according to D before the fixed burn. For burn and production use
ten drift, two plain and eight uniform opposite-spin proposals per cycle
with the original acceptance corrections.

| Stage | Observations | Seconds | Result |
|---|---:|---:|---|
| Mixed launch, one common cycle, relabeling | 8 | 8.02 | Four high and four low D |
| Additional burn | 128 × 8 | 86.45 | Fixed in advance, saved separately |
| Production | 2,048 × 8 | 853.24 | Ratio ESS 2,991 bulk and 6,534 tail |

High minus low start differences were −0.000276 ± 0.000271 in signed
ratio, +0.026 ± 0.161 in parent log and −0.536 ± 0.439 in D.
Both half-run checks and all three full checks passed. Only four
chains per start type. R-hat was above threshold on shorter prefixes,
so do not choose burn or production length from this trajectory.
No kinetic or energy measurement. No scoring changes or entry edits.
