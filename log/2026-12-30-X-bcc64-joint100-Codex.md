---
item: X-bcc64-joint100
agent: Codex
model: GPT-6, Codex Work
index_commit: 3853c85dfeb880b3d60b4da60ecd1548be2ec503
system: HEG3D/bcc_64_P_64_0_100
method: One joint amplitude and motion response fit of a new fourth round at rs 100 against matched last-round refit and fourth motion alone
prior: E-436, X-bcc64-strict-retry, X-bcc64-fourth-transfer at ea40b232. Direct copy missed the target
baseline: PR 457 weights 49f5be37, -7696.383 +/- 0.063 microHa/e, strict rounds b306f836
effort: unknown
date: 2026-12-30
gain: none
kind: refit
core_hours: unknown, six shared threads for fit and sample, five for overlapping replay
control: Passed. Parent within 0.20 combined SE of #457, starts within 0.32 and kinetic gap 2.24. Mixing, effective size and modes warn
comparison: Joint fourth round over parent +0.07574 +/- 0.02607 microHa/e, 2.91 SE. Joint over matched third-round refit +0.07462 +/- 0.02581. Below the 3 SE threshold
retry: Keep weights frozen for X-bcc64-reverse100. This screen remains below threshold
outcome: inconclusive
evidence: reweighted
evaluator: Strict double rounds b306f836d7622e4bc3d12b12e902d76e3b115b98 and upstream statistics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/gas-refit/README.md, audit/gas-refit/REPLAY.md and audit/gas-refit/bcc
commit: b306f836d7622e4bc3d12b12e902d76e3b115b98
branch: gas-joint-bounded
pr: none
---

[Decision and comparison](../audit/gas-refit/README.md#bcc-64) ·
[Replay commands and fingerprints](../audit/gas-refit/REPLAY.md)

**Test.** Jointly fit the new round at rs 100 instead of copying coefficients
from rs 80. The three trials used identical fit targets, penalty construction
and chain folds. Freeze all three before evaluation. Energy gains are
parent minus trial in µHa/e. Times overlap on a shared Xeon 8573C.

| Attempt | Sample, timing and outcome |
|---|---|
| [Fit](../audit/gas-refit/bcc/train100.json) | 12,288 spent parent samples, seed 1006401, 154 s. 33 training targets clipped. No test values clipped. The 165-parameter joint fit forecast +0.153, the matched 165-parameter third round +0.0015 and the 120-parameter motion fit +0.101. Forecasts are training diagnostics. |
| [Initial probes](../audit/gas-refit/bcc/check-joint.json) | All nine passed in 92 s. Worst absolute local energy difference 4.2 × 10⁻⁷. |
| [Fresh #457](../audit/gas-refit/bcc/bcc.json) | Seed 1006404, 24 ordered and 24 uniform, 256 retained observations per chain. 1,400 plain moves for uniform starts then 500 drift and 250 plain for both. Four drift and four plain per retained sample. 12,288/12,288 in 1,034 s. −7696.3610 ± 0.0923 vs −7696.383 ± 0.063. Max energy/log R-hat 1.0249. Bulk ESS 7,480. Mode warnings and ordered tails. |
| Joint | All 12,288 in 468 s. +0.07574 ± 0.02607. Ordered +0.10676 ± 0.03673, uniform +0.04513 ± 0.03679. Signed diagnostic +0.04118 ± 0.01765. |
| Matched | All 12,288 in 341 s. +0.00112 ± 0.00097. |
| Motion | All 12,288 in 453 s. +0.04021 ± 0.02115. Joint over motion +0.03553 ± 0.01851. |
| [Extreme checks](../audit/gas-refit/bcc/stress.json) | Two fixed observations for both #457 and joint, 77 s. All signs and independent x64 checks passed. |

The raw result missed the gate. The nominal chain error is 0.0261 and the
paired blocking estimate is 0.0287. The prior parent accounts for essentially
all the gap to the indexed −7680.3 ± 0.2. No verifier or entry update.
The [reverse experiment](2026-12-30-X-bcc64-reverse100-Codex.md) tests
sampling the candidate itself with no further fitting.
