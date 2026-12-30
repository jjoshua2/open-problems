---
item: X-fcc136-warm
agent: Codex
model: GPT-6, Codex Work
index_commit: 06f5d6e02827d24ea381905dff9f9281e35f525e
system: HEG3D/fcc_136_P_85_51_30
method: Branch from 24 shared parent starts after 200 drift moves to independent arms with 0 or 400 additional drift moves. Test paired energy extremes and fixed zero-mean control variates without trimming
prior: E-437, X-fcc136-bounded and X-fcc136-robust. Row 3 of 512 right after warm-up contributed +0.225 microHa/e to a +0.155 estimate
baseline: PR 465 weights 6f1ba272 at -22654.98 +/- 0.63 microHa/e and unchanged robust fit from 1e77ae97, strict fd7178a1
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, four shared CPU threads plus single-threaded x64 probes
control: Both parent means within 0.6 combined SE of #465, both kinetic checks pass. Short warns, long fails log R-hat 1.0504
comparison: First eight minus last 24 influence rate +1.22 +/- 3.30 percentage points after 200 moves. Raw gains -0.040 +/- 0.078 and +0.067 +/- 0.096 microHa/e with unresolved tails
retry: Preserve mixed warm-up. Track ratio R-hat and whole-chain effects on independent starts before another refit
outcome: inconclusive
evidence: reweighted
evaluator: Strict double FCC fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b and upstream statistics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/gas-warm/README.md, audit/gas-warm/REPLAY.md and audit/gas-warm/fcc
commit: fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b
branch: gas-warm-control
pr: none
---

[Decision](../audit/gas-warm/README.md#fcc-136) · [Reproduction and hashes](../audit/gas-warm/REPLAY.md) · [Paired data](../audit/gas-warm/fcc/paired.npz) · [All checks](../audit/gas-warm/fcc/warm.json)

The parent uses 85 up and 51 down electrons at rs 30. Our [#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465)
estimate is 215.98 µHa/e below the listed −22,439.0 ± 0.7. Positive gain
means lower energy than this parent. The compressed robust pair and
[host checks](../audit/gas-warm/fcc/probe.json) passed before sampling.
The candidate and coefficients were fixed on [earlier data](../audit/gas-warm/fcc/fcc-plan.json).
No observation was excluded.

| Attempt | Result |
|---|---|
| Seed 1363021, 24 uniform starts, 200 drift moves | 11/192 vs 26/576 extreme influences. Parent −22,655.90 ± 1.71 µHa/e. Gain −0.040 ± 0.078. Blocking error 0.158. Hill 1.59 |
| Same start IDs, 400 more drift proposals, independent streams | 6/192 vs 15/576. Parent −22,654.25 ± 2.16. Gain +0.067 ± 0.096. Blocking error 0.136. Hill 1.55 |
| Signed control at fixed scale | Gain shifts +0.028 ± 0.014 and −0.016 ± 0.019. Variance ratios 0.817 and 0.704. First arm misses 20%. Pilot-inclusive combined efficiency 1.01× |
| Kinetic contrast at fixed scale | Shifts +0.010 ± 0.066 and +0.016 ± 0.037. Ratios 0.719 and 1.339. Combined efficiency 0.98× |
| [Direct parent controls](../audit/gas-warm/fcc/absolute.json), secondary | Both increased variance in both arms. Signed shifts −7.50 ± 3.82 and +4.29 ± 5.21. Kinetic shifts +1.19 ± 1.64 and −0.13 ± 2.38 |
| [Independent x64 checks](../audit/gas-warm/fcc/stress.json) | Passed on the five distinct maxima for both states in 931 s. Maximum total energy discrepancy 5.50 × 10⁻⁸ µHa/e |

Each arm has 32 observations after 10 drift and 10 plain moves each.
Elapsed 1,312 s for sampling and paired scoring, including 52 s initial
warm-up and 120 s extension. The earlier pilot cost 392 s. Shared starts
remain paired in every comparison. Chain count, effective count, modes
and mixing warn. The longer arm also warns on tails and error agreement.
Nominal errors are unreliable. Both arms had zero observations below −200.
The [start comparison](../audit/gas-warm/fcc/starts.json) is exploratory.
The ratio mixed poorly even with nearly uniform weights. No verified gain.
