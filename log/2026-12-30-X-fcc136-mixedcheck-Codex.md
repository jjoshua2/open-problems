---
item: X-fcc136-mixedcheck
agent: Codex
model: GPT-6, Codex Work
index_commit: 236be0fcf85d1fbe804a8b66beb0376efd602f98
system: HEG3D/fcc_136_P_85_51_30
method: Validate the fixed mixed launch through longer production with independent parent chains, both energies and the unchanged pilot controls. No new fits
prior: E-437, X-fcc136-mixedburn (18 of 128 drift vs zero mixed at move 200), X-fcc136-warm (ratio R-hat 1.15 and 1.20 after drift). Separate from Claude's 274 and old compiler checks
baseline: PR 465 parent 6f1ba272 -22654.98 +/- 0.63 microHa/e, frozen robust 1e77ae97, strict fd7178a1
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, three shared CPU threads plus independent single-threaded x64 probes
control: No low starts or later low draws. Parent 2.86 combined errors above #465. Both kinetic checks pass. Ratio R-hat 1.178 and paired tails miss
comparison: Robust gain +0.0166 +/- 0.0793 nominal microHa/e vs #465. Fixed signed control cuts estimated variance 12.4 percent. Efficiency 0.83 including pilot
retry: Use a separate longer log-only pilot with independent starts to check signed ratio and fit a production budget before expensive energies
outcome: mixed
evidence: reweighted
evaluator: Strict double FCC fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b and upstream statistics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/gas-warm/README.md, audit/gas-warm/REPLAY.md and audit/gas-warm/fcc
commit: fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b
branch: gas-warm-control
pr: none
---

[Decision](../audit/gas-warm/README.md#independent-mixed-production) · [Commands](../audit/gas-warm/REPLAY.md) · [Raw arrays](../audit/gas-warm/fcc/production.npz) · [Report](../audit/gas-warm/fcc/production.json)

Test the new launch through longer production with a fresh bank. Frozen
[#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465)
parent, 215.98 µHa/e below the listed reference on earlier own sampling.
The same strict [probe](../audit/gas-warm/fcc/probe.json) and compressed
weights as in [the drift comparison](../claims/X-fcc136-warm.md) were used.
Absolute energies and gains below are in µHa/e. Positive gain favors the trial.

| Attempt | Observations |
|---|---|
| Seed 1363051, 32 uniform starts, 20 fixed blocks of 7 drift and 3 plain | At 200 proposals, zero below −200. Zero at the first draw and throughout production |
| 64 cycles of 10 drift then 10 plain | Signed ratio R-hat 1.234 at cycle 32 and 1.178 at cycle 64. IAT 13.12 cycles. Bulk ESS 122. Log amplitude R-hat 1.027 on scored cycles |
| 1,024 pairs, even cycles | Parent −22,650.21 ± 1.54. Robust −22,650.22 ± 1.56. Raw gain +0.0166 ± 0.0793. Blocking error 0.0634. Paired Hill 1.58, sign reversal when omitting chain 14 |
| Signed and kinetic contrasts with frozen slopes | Shifts −0.0039 ± 0.0081 and +0.0387 ± 0.0548. Variance ratios 0.876 and 2.287. Pilot-inclusive efficiencies 0.83× and 0.32× |
| Absolute parent controls, secondary | Signed shift +1.06 ± 2.16 and kinetic shift −0.86 ± 1.24. Both increase variance |
| [Extreme x64 checks](../audit/gas-warm/fcc/stress-production.json) | Passed on both states at both selected maxima in 232 s. Maximum total discrepancy 5.34 × 10⁻⁸ µHa/e |

Sampling took 584 s and two scoring passes 256 and 217 s including
ratio evaluation. Prior pilot 392 s. Parent warns on R-hat, effective
count and modes. The gain is far below 0.5 and three errors. The nominal
errors cannot support a record. Keep the launch improvement separate
from the unresolved comparison. No trimming or pooling.
