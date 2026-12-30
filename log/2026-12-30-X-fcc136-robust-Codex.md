---
item: X-fcc136-robust
agent: Codex
model: GPT-6, Codex Work
index_commit: 4d0d95bb6641521f8f61a8e92be2d60502be89c2
system: HEG3D/fcc_136_P_85_51_30
method: Robust fit of the 12 pair lifts from chain gradients using Hermiticity, positive regularized curvature and signed amplitude constraints. Compare same curvature with ordinary gradients
prior: E-437, X-fcc136-lift-recheck and X-fcc136-bounded. Raw bounded gain +0.043 +/- 0.174 microHa/e on 1536, heavy tails
baseline: PR 465 weights 6f1ba272 at -22654.98 +/- 0.63 microHa/e, strict double fd7178a1. Earlier constrained refit ed67ff1b
effort: unknown
date: 2026-12-30
gain: none
kind: refit
core_hours: unknown, three shared CPU threads for sampling and scoring. Fixed x64 checks used two pinned cores
control: Passed. Parent within 0.97 combined SE of #465. Kinetic z 0.44. Warnings for chains, mixing, ESS, tails and modes
comparison: Robust +0.1550 +/- 0.2158 nominal microHa/e over #465 on 512 observations. Difference from ordinary -0.0056 +/- 0.0139. Heavy tails prevent a reliable energy verdict
retry: Keep influence and leave-one-chain diagnostics. On independent training chains test whether extreme energy contributions concentrate near warm-up. Freeze any change before evaluation
outcome: inconclusive
evidence: reweighted
evaluator: Strict double FCC fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b and upstream statistics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/gas-order/README.md, audit/gas-order/REPLAY.md and audit/gas-order/fcc
commit: fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b
branch: gas-order-robust
pr: none
---

[Decision](../audit/gas-order/README.md#fcc-136) · [Commands and controls](../audit/gas-order/REPLAY.md)

**Test.** Change the aggregation of 24 chain gradients while holding
the regularized curvature and trust limits fixed. Estimate the
direction on the [spent trial positions](../audit/gas-refit/fcc/reverse.npz)
and test both complete fits on new samples of the parent. Positive
gain means lower energy in µHa/e. No clipping during evaluation.
This is distinct from the 274 replay and the 184 verifier pair.

| Attempt | Evidence |
|---|---|
| [Native fixture](../audit/gas-order/fcc/probe.json) | Strict binary passed. Eight log checks, three derivative and energy comparisons. Reconstructed all 1,536 training ratios to 4.8 × 10⁻¹⁴ in 24 s on the prior seed 1363003. |
| [Fit and stability](../audit/gas-order/fcc/fit.json) | Training pencil 160 from seed 1363001. Mean-gradient and Huber fits used four held-out chain folds and all 24 single-chain deletions. Worst omission cosine −0.747 and +0.998, respectively. Robust forecast +0.142, below +0.5. Used the small diagnostic budget. |
| [Fixed probes](../audit/gas-order/fcc/numerics.json) | Both new states passed all three inputs including the compressed pair, 365 s. Worst absolute local energy discrepancy 2.88 × 10⁻⁸. [Model hashes and cancellation](../audit/gas-order/fcc/models.json). |
| [Fresh sample](../audit/gas-order/fcc/fresh.npz) | Seed 1363011, 16 uniform starts with 200 drift proposals, then 10 drift plus 10 plain per observation. Retained 512/512. 185 s, drift acceptance 61.9%, plain 25.9%. |
| [Parent control](../audit/gas-order/fcc/results.json) | All 512 scored in 108 s including derivatives. −22660.53 ± 5.70 vs −22654.98 ± 0.63. Max split R-hat 1.0391, bulk ESS 517, tail ESS 506, tail index 2.98. Warnings on chain count, R-hat, ESS, tails and modes. |
| Robust | All 512 in 100 s. +0.1550 ± 0.2158 nominal. Signed diagnostic +0.1351 ± 0.2232. Reweighted kinetic z 0.48. Signed overlap 0.99991, largest weight 0.235%, weight count 511.64. No sign changes. |
| Ordinary | All 512 in 88 s. +0.1606 ± 0.2099 nominal. Signed overlap 0.99991, largest weight 0.229%, weight count 511.66. No sign changes. |
| [Extreme checks](../audit/gas-order/fcc/stress.json) | Rows 3 and 168, highest influence and most cancellation. Parent and both new states agreed with packaged x64 and upstream Ewald on both positions. Six comparisons, 148 s. Largest absolute local energy error 7.59 × 10⁻⁹. |

**Decision.** The robust direction is much more stable to losing one
training chain. The energy comparison remains inconclusive. The paired
influence tail estimates were 1.76 and 1.52, respectively. For the
robust trial the first half gave +0.526 ± 0.475 and the second −0.149
± 0.135. Leaving out chain 3 changed the full comparison to −0.042.
This sensitivity calculation does not enter the score. All positions
remain in the estimate. The prior state already accounts for essentially
all the gap to the indexed −22439.0 ± 0.7. No update to
[#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465).
