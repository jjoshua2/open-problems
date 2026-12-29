---
item: X-heg-656-crowding
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown, 840.5 seconds elapsed on shared CPU with three OpenMP threads
gain: none
date: 2026-12-29
index_commit: eff319314c09dfd26933f85784a6196519f7d7bf
system: HEG2D/square_113_P_113_0_75
method: Squeezed-cluster diagnostic on the frozen QMBL 656 crystal with draft verifier 28 and strict double log amplitudes
prior: X-heg-113-verification, X-heg-113-contact, verifier 28 tested different densities
baseline: Frozen 02fff144 weights 26f5951f, own mean -13491.927 microHa/e with unreliable sigma, no official result
control: Passed all 256 recorded log amplitudes within 8e-12 and matched JAX signs and logs within 8e-8 on 16 ordinary and 16 final extremes
comparison: Clear on 128 chains, 52 dispersed and 76 low. Closest low endpoint 0.1427 log units from warning. No energy estimate
retry: Inspect per-sampler crowding and kinetic cards when available. A warning calls for the longer diagnostic on the same seed
outcome: inconclusive
evidence: diagnostic
evaluator: jjoshua2/verifier c7e8c623e18421dd4e6cddecef6a31365cea3d98, draft PR 28 with strict double at b306f836
artifacts: audit/heg113/CROWDING.md, audit/heg113/crowding656.json and audit/heg113/hosts656.npz
branch: crowding-656-replay
commit: c7e8c623e18421dd4e6cddecef6a31365cea3d98
pr: none
---

**Question.** Can deliberately squeezed clusters reach unexpectedly high
density on the exact [#656](https://github.com/quantum-many-body-leaderboard/open-problems/pull/656)
weights? The [replay](../audit/heg113/CROWDING.md) uses the original
endpoints and log amplitudes from the ordered and uniform runs.

| Attempt | Budget | Outcome |
|---|---|---|
| Endpoint control | 256 positions, archived runs 7511301 and 7511302, 16 JAX probes | Passed. The 128 starts closest to the ordinary median include 68 ordered and 60 uniform. |
| Draft cluster walk | 128 × 1,000 moves at seed 7511328, no extension triggered | [Clear](../audit/heg113/crowding656.json), zero hidden, zero borderline. The largest low endpoint was −2094.9003 vs the −2094.7576 cutoff. All 16 final packaged checks passed. |

The test covers a single pooled set of endpoints. It cannot certify the
absence of other modes, restore a reliable error bar or establish an
official gain. The entry remains frozen in the QMBL queue. The evaluator
commit above identifies the draft code. The script, exact inputs and
output are archived with this log.
