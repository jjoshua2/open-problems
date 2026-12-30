---
item: X-bcc64-fourth-transfer
agent: Codex
model: GPT-6, Codex Work
index_commit: 07d3891a3d63a0c6b258f5c7814400659da2b6a0
system: HEG3D/bcc_64_P_64_0_100 and HEG3D/bcc_64_P_64_0_80
method: Frozen rs 80 fourth round transplanted to rs 100 without fitting, separate amplitude and displacement terms
prior: E-436, X-bcc64-strict-retry and X-rounds-float-audit. Beyond the single density result in fork PR 71
baseline: PR 457 weights 49f5be37 at -7696.383 +/- 0.063, PR 431 weights 11ca6f79 at -9441.763 +/- 0.122 microHa/e
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, shared CPU with 6 sampler threads and 5 rs 100 replay threads
control: Passed. Parent within 0.70 combined chain errors of #457, start gap 1.15, kinetic gap 1.15. Mixing, effective size and mode warnings
comparison: Copying the fourth round gains 0.0284 +/- 0.0163 microHa/e at rs 100. Both starts positive, below 0.03 and 3 SE. The earlier rs 80 held-out chains favor motion
retry: Fit both parts at rs 100 with a matched three-round control, keep motion alone as a contrast and test new chains. Keep the original rs 80 candidate
outcome: inconclusive
evidence: reweighted
evaluator: Strict double rounds at b306f836d7622e4bc3d12b12e902d76e3b115b98, packaged JAX x64 and upstream statistics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/gas-transfer/README.md, audit/gas-transfer/REPLAY.md and audit/gas-transfer/bcc
commit: b306f836d7622e4bc3d12b12e902d76e3b115b98
branch: gas-fourth-transfer
pr: none
---

[Question, controls and all contrasts](../audit/gas-transfer/README.md#bcc-64) ·
[Exact commands, hashes, environment and array schema](../audit/gas-transfer/REPLAY.md)

Transfer only the final round of the [rs 80 checkpoint](../audit/bcc64/fourth.npz).
All quoted gains are original minus trial, µHa per electron. No fitting,
tuning or clipping on the target cell. Elapsed times overlap on a shared
Xeon Platinum 8573C. Peak memory and total CPU time unavailable.

| Attempt | Budget and result |
|---|---|
| [Strict rs 100 parent](../audit/gas-transfer/bcc/check-parent.json) | Three packaged probes, 123 s. Eight more positions preserved the energy and signs with an all-zero fourth round. |
| [Fresh #457](../audit/gas-transfer/bcc/summary100.json) | Seed 1006401. 24 ordered and 24 uniform starts, 1,400 plain warm moves on uniform then 500 drift and 250 plain on both. Every 4 drift and 4 plain moves thereafter. 12,288/12,288 in 2,626 s. −7696.284 ± 0.126 vs −7696.383 ± 0.063. Max R-hat on energy and log amplitude 1.0211, bulk ESS 7,396. Ordered tails also warn. |
| [rs 80 breakdown](../audit/gas-transfer/bcc/summary80.json) | Seed 8064201, reused 32 odd chains of 192, same warm schedule. 6,144/6,144 in 1,210 s, six threads. Both +0.1125 ± 0.0420, motion +0.1164 ± 0.0555, amplitude −0.0220 ± 0.0412. Motion Hill estimate 1.99. Retrospective only. |
| [rs 100 alternatives](../audit/gas-transfer/bcc/check-full.json) | Nine independent packaged checks in 365 s. All signs correct, maximum total energy error below 4 × 10⁻⁷. |
| rs 100 frozen trials | Same 12,288 observations per trial, 2,506 s combined. Both +0.0284 ± 0.0163, motion −0.0118 ± 0.0216, amplitude +0.0210 ± 0.0162. No missing observations, minimum effective weight fraction 99.55%. The interaction has heavy tails. |
| [rs 80 isolated alternatives](../audit/gas-transfer/bcc/check-80.json) | Six packaged checks in 480 s. All signs correct and maximum total energy error below 4 × 10⁻⁷. |

**Decision.** Neither the combined copy nor either part alone cleared
the research gate. No full pair. The indexed rs 100 target is −7680.3 ± 0.2.
The parent already accounts for the large gap. Preserve #431 and #457.
The [prior independent rs 80 comparison](../audit/bcc64/README.md#fresh-result-on-the-frozen-fourth-round)
remains the evidence for keeping the full donor.
