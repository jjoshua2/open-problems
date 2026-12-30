---
item: X-bcc64-order100
agent: Codex
model: GPT-6, Codex Work
index_commit: 2789f601cd627268622a33f9958f191165a14728
system: HEG3D/bcc_64_P_64_0_100
method: Track Bragg order, log amplitude, energy and paired gain throughout fresh extended trajectories of the frozen joint round, compare with the two archived tests
prior: E-436, X-bcc64-joint100 and X-bcc64-reverse100. Independent test +0.04476 +/- 0.02556 microHa/e, mixing and mode warnings
baseline: PR 457 parent 49f5be37 at -7696.383 +/- 0.063 microHa/e and joint 27afc17d, strict double b306f836
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, six shared CPU threads sampling and four on the extreme replay
control: Combined kinetic check passed. Parent within 0.70 combined SE of #457. Combined chain count and ESS warn. Both 12-chain subsets fail chain count alone
comparison: Full trace order R-hat 1.0070, IAT 7.48 blocks. Gain +0.0370 +/- 0.0355 microHa/e on every fourth block. Late minus early half -0.0783 +/- 0.0608
retry: Keep the mixed warm-up. For a new precision test use long independent trajectories with an adequate chain count per start and a budget based on blocking. Do not extend the pilot
outcome: inconclusive
evidence: reweighted
evaluator: Strict double rounds b306f836d7622e4bc3d12b12e902d76e3b115b98 and upstream statistics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/gas-order/README.md, audit/gas-order/REPLAY.md and audit/gas-order/bcc
commit: b306f836d7622e4bc3d12b12e902d76e3b115b98
branch: gas-order-robust
pr: none
---

[Order plot and decision](../audit/gas-order/README.md#bcc-64) · [Setup, inputs and replay](../audit/gas-order/REPLAY.md)

**Test.** Check whether structural fluctuations explain the small apparent
loss of stationarity in [the joint trial](../audit/gas-refit/README.md#bcc-64).
The joint SHA-256 was `27afc17dc88e7b4f594a2b9eec1c93cdda3edbe38009fa582688e89408e807a2`.
Energies and gains are µHa per electron. Positive gain means lower energy.
No pooling or clipping.

| Attempt | Result and limitations |
|---|---|
| [Parent trajectory](../audit/gas-order/bcc/bcc-order.json) reanalysis | Seed 1006404. 48 × 256. Reproduced the prior paired estimate. Order R-hat 1.0262. Fit the log-amplitude slope here only. |
| [Previous direct trial](../audit/gas-order/bcc/direct-order.json) reanalysis | Seed 1006405. 64 × 320. Order R-hat 1.0171. The frozen slope accounts for 61.8% of between-chain variation in log amplitude. |
| [New trajectories](../audit/gas-order/bcc/pilot.npz) | Seed 1006411. Uniform starts had 1,400 plain proposals. Both starts then had 500 drift and 250 plain. Warm-up 52 s. 12+12 chains, 1,024 blocks of four drift and four plain, 24,576 order values and 6,144 matched energy positions, all retained as planned. Acceptance 59.6% drift, 18.0% plain. 768 s including warm-up. |
| [Pilot comparison](../audit/gas-order/bcc/pilot-order.json) | Direct −7696.30588 ± 0.13658. Matched parent −7696.26887 ± 0.15133. Raw gain +0.03701 ± 0.03545, blocking error 0.04683, signed diagnostic +0.06335 ± 0.02731. Ordered +0.06503 ± 0.05455, uniform +0.00783 ± 0.04649. No flips. Signed overlap 0.99829. Weight count 6,049 of 6,144, max share 0.0464%. |
| [Packaged stress checks](../audit/gas-order/bcc/stress.json) | 72 s. Most extreme order and peak paired influence on the energy rows. All four x64 checks passed. Largest absolute local energy difference 4.81 × 10⁻⁹. |

Combined kinetic z 1.29, bulk ESS 5,999, tail ESS 5,955. The combined
diagnostic warns on ESS and chain count. Each start group has 12 chains
and fails the count requirement. Both warn on ESS. Ordered also warns
on error disagreement and uniform on tails. Combined energy tail estimate
3.25 and influence tail estimate 2.55. One chain can move the gain by
0.0184. Estimated order fell by 0.00068 ± 0.00159 from first to last
quarter, while the paired gain fell by 0.119 ± 0.095. These overlapping
diagnostics provide no reliable time trend.

**Decision.** The structural warning is consistent with short trajectories
of a slow observable. The pilot does not establish a record or rule out
slower modes. The old parent accounts for nearly all the apparent gap
to the indexed −7680.3 ± 0.2. Keep [#457](https://github.com/quantum-many-body-leaderboard/open-problems/pull/457)
unchanged.
