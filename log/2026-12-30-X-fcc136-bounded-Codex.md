---
item: X-fcc136-bounded
agent: Codex
model: GPT-6, Codex Work
index_commit: 3853c85dfeb880b3d60b4da60ecd1548be2ec503
system: HEG3D/fcc_136_P_85_51_30
method: Guard ill-conditioned pair-lift directions before evaluation and constrain the exact 12 coefficient solve on fit data alone
prior: E-437, X-fcc136-lift-recheck and X-fcc136-compiler. Separate from Claude's 274 recheck and the 184 verifier pair
baseline: PR 465 weights 6f1ba272, -22654.98 +/- 0.63 microHa/e. Unbounded #72 refit failed a compressed-pair kinetic comparison
effort: unknown
date: 2026-12-30
gain: none
kind: refit
core_hours: unknown, three shared threads for sampling and paired energies, two for the streamed JAX reference
control: Passed fixed and extreme probes, kinetic check and agreement with #465. Heavy tails and mixing warnings, nominal errors unreliable
comparison: Candidate sampled directly on 1536 new observations. Reweighted #465 minus bounded trial +0.0434 +/- 0.1738 microHa/e nominal. No meaningful gain established
retry: Keep the constrained solve and compressed-pair test. Require an independent fit-only forecast and a stronger reason to spend a larger bank. No rescue of the earlier state
outcome: inconclusive
evidence: reweighted
evaluator: Strict double FCC fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b and upstream statistics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/gas-refit/README.md, audit/gas-refit/REPLAY.md and audit/gas-refit/fcc
commit: fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b
branch: gas-joint-bounded
pr: none
---

[Decision](../audit/gas-refit/README.md#fcc-136) ·
[Exact inputs, limits and commands](../audit/gas-refit/REPLAY.md)

**Question.** Can a bounded optimization pass the failed compressed-pair
test and improve the 136-electron state at rs 30? Preserve the original
[failed check](../audit/gas-transfer/fcc/check-refit.json) and keep every
other parameter fixed. Gains are original minus trial, µHa/e.

| Attempt | Evidence and limitations |
|---|---|
| [Fixed binary check](../audit/gas-refit/fcc/probe.json) | Eight log positions and three gradients and energies. Strict double passed. |
| [Condition and fit](../audit/gas-refit/fcc/bounded.json) | The old trial failed both support and conditioning. Its component condition on the failed position was 20,938. The constrained fit on the same 160 training rows reduced it to 22.58. One solve, 26 iterations. Apparent training gain 3.636. No use of the earlier test bank. |
| [Same three probes](../audit/gas-refit/fcc/check-refit.json) | 198 s. No relaxed tolerance. On the compressed pair the absolute errors for local energy and gradient kinetic fell to 4.8 × 10⁻⁹ and 3.4 × 10⁻⁸ or below. |
| [Fresh candidate](../audit/gas-refit/fcc/fcc.json) | Seed 1363003, 24 uniform starts, 200 warm drift moves, then 10 drift and 10 plain per observation. All 24 × 64, 705 s for sampling. −22656.45 ± 3.93 nominal, kinetic z 0.37. Warnings on chain count, log/energy R-hat 1.029, ESS, settling, modes and tails (1.75). |
| Original on the same rows | 1,536 paired observations. Two energies per position took 713 s. Parent −22656.40 ± 4.00, within 0.35 combined errors of #465. Raw gain +0.0434 ± 0.1738 nominal, signed diagnostic +0.1152 ± 0.2407. Influence tail estimate 1.46. Total stage 1,442 s including both derivative checks. |
| [Extreme checks](../audit/gas-refit/fcc/stress.json) | 203 s. Both states on the maximum condition and maximum influence positions. All four passed against streamed JAX x64 and upstream Ewald. |

The fit fixes this failure mechanism on the tested trial. It does not
certify the old state or establish an energy win. The indexed target
−22439.0 ± 0.7 was already surpassed by the earlier estimate for #465.
No new entry or verifier score.
