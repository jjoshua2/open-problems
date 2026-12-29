---
item: X-heg-113-contact
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown (shared CPU, timings in linked JSON, no GPU)
gain: none
date: 2026-12-29
index_commit: a7a430ec4be1dc705dac9d069be79cbbd7df0e4d
system: HEG2D/square_113_P_113_0_75
method: Rebuild a floating triangular crystal using the archived rounds model and repair the last radial contact
prior: E-428 X-floating-crystal-2d, F-169, X-refit-113p75-verifier-muse and upstream PR 182
baseline: Upstream PR 182 -13444.004 +/- 0.722 microHa/e. Unarchived crystal -13492.50 +/- 0.11 by own sampling
change: Compare frozen rebuilt parameters with and without extrapolating u2 at contact, random and ordered starts
gate: Seek >3 combined SE over PR 182 with consistent starts. Failed mixing or missing full pair stays screen only
budget: Up to six CPU core hours staged from a small fixed seed pilot. No rerolls
control: Double local energies matched packaged reverse AD on two positions within 5.51e-14 Ha. Original float build failed
comparison: About 48 microHa/e below the claim in PR 182 in independent screens. Contact-only gains below three SE. Early ordinary kinetic check failed
retry: Preserve frozen weights and measure both full samplers with adaptive warm-up and independent kinetic checks
outcome: mixed
evidence: diagnostic
evaluator: Rounds feb32fbd in double precision. Packaged energy and adaptive rule from research 2.9.1 at 0cc96966e85493fce7f28d19c43e365bd15eec0d
artifacts: audit/heg113/README.md and linked raw results
branch: gas-repair-review
commit: feb32fbdaeeee386b8d81034cb35e77aefdba446
pr: https://github.com/jjoshua2/open-problems/pull/62
---

The old 113 file was absent at E-428. Rebuilt from the archived 69 crystal.
Only the first radial coefficient in the last round differs between the matched arms.
[Weights](../audit/heg113/params.npz) SHA-256 `26f5951fb5878125e87f9bfe921059283b175880425cf7bb255ff948401bd2b8`.

| Diagnostic | Result in µHa/e or check |
|---|---|
| Seeds 750113 and 750114, 24 chains × 16, 400 drift warm-up | Both uniform pilots trapped. Preserve the extreme tails |
| Seed 750213, 32 × 32 ordered, 300 drift warm-up | Repaired −13,491.76 ± 0.32. Raw minus fixed +0.82 ± 0.61 |
| Seed 750214, 32 × 32 uniform, 2,300 plain then 300 drift | Repaired −13,492.30 ± 0.18. Raw minus fixed +0.66 ± 0.29 |
| Seed 750313, 48 × 96 uniform plain, 2,300 burn, thin 113 | −13,491.71 ± 0.25. Kinetic gap −3.25 SE overall. Exact first 768 energies retained |
| Seed 750513, uniform plain with adaptive burn | 32 × 32, burn 10,850, thin 113. −13,491.38 ± 0.34. Kinetic gap +2.49 SE |

The gain over the capped state and the effect of the single coefficient are
different comparisons. No matched full pair or organizer result. The stable
pin advanced between checks, from fff2a682 to 0cc96966. No sampler switched
engines mid-run. Training PR 62 covers a separate float Laplacian discrepancy
on two sizes. It does not change these double screens.

[Evidence, scripts and next test](../audit/heg113/README.md)
