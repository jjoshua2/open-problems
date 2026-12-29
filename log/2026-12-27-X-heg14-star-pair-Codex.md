---
item: X-heg14-star-pair
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: 16.5
gain: 3.81 +/- 0.21 microhartree/e paired research over the exact checkpoint in 52
date: 2026-12-27
system: 3D HEG sc N14 7+7 rs30 Gamma
outcome: mixed
evidence: screen
branch: codex/heg-cross-motion
commit: feb8263f56564071504af11460f0a102da88ca9a
pr: 593
index_commit: 723f91e278f825a145d002229376d43802a518d4
method: Star14 signed two-sided comparison and reduced upstream score
prior: Q-02, E-273
baseline: PR 52 daa3b64b… checkpoint and separate reference −22883.44 ± .68 µHa/e
control: 60 independent inputs passed, 8192 first screen failed R-hat, alternate 49152 screen qualified
comparison: Signed native gain 3.81 ± .21 µHa/e over PR 52. No complete verification pair
retry: Complete both full samplers on faster hardware. Keep PR 593 frozen
evaluator: Reduced upstream 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be. Incomplete research pair 93bfcc4760c29f6d48468a032815febfd22f6ccd
artifacts: https://github.com/jjoshua2/open-problems/blob/feb8263f56564071504af11460f0a102da88ca9a/research/heg-periodic-fields/starpair/README.md
---

**New [entry #593](https://github.com/quantum-many-body-leaderboard/open-problems/pull/593)** at [607e0a4c7](https://github.com/jjoshua2/open-problems/tree/607e0a4c75f4245c847de1743c42f27a1cc4e7f9/submissions/HEG3D/sc_14_P_7_7_30/2026-12-27_jjoshua2_star14). Format CI passed. Keep frozen. This is a single reduced upstream run. QMBL measurements are pending.

[Research report and replay](https://github.com/jjoshua2/open-problems/tree/feb8263f56564071504af11460f0a102da88ca9a/research/heg-periodic-fields/starpair) · [Numerical controls](https://github.com/jjoshua2/open-problems/tree/feb8263f56564071504af11460f0a102da88ca9a/research/heg-periodic-fields/starpair/reference14.md) · [Scorer cards](https://github.com/jjoshua2/open-problems/tree/feb8263f56564071504af11460f0a102da88ca9a/research/heg-periodic-fields/starpair/data/scorer) · [Training](https://github.com/jjoshua2/open-problems/tree/feb8263f56564071504af11460f0a102da88ca9a/research/heg-periodic-fields/shells) · [Plan](https://github.com/jjoshua2/open-problems/tree/feb8263f56564071504af11460f0a102da88ca9a/research/heg-periodic-fields/starpair/plan.md)

**Measurement.** −22977.92 ± 2.96 µHa/e, 94.48 ± 3.04 below the listed [#7](https://github.com/quantum-many-body-leaderboard/open-problems/pull/7) value −22883.44 ± .68 used by the scorer. Unchanged upstream 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be with the alternate sampler, 520230202, 128 chains × 384 after 28,000 single-electron burn moves. Log-amplitude R-hat 1.0158 warning. All nine physics gates passed, kinetic discrepancy 1.04 SE. Qualified only for this 49,152-sample budget. The scorer requests further verification against a nonvariational reference. No official record claim.

**Failures.** Research-stable 2.2 pin 93bfcc4760c29f6d48468a032815febfd22f6ccd, 520230101/102, stopped during first run for cost, 8,192/65,536 samples reported, no score. Index held at 83200af54 throughout. The reduced upstream first-sampler screen, 520230201 at 8,192, failed R-hat 1.0849. Do not pool it. Both cards have an undefined 0.1% Hill diagnostic. Kept both outputs. The longer independent run finished within 4 h. Peak process RSS below 2.62 GiB.

**Comparison.** [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) merged unchanged at checkpoint daa3b64b… The published target and the older accelerated first-sampler-twice estimate on #52 answer different questions. Compared directly on new two-sided mixtures of squared states, 32 × 8192 draws each from seeds 62401018 and 62401019 with distinct step sizes, Star14 saved 3.63 ± .31 and 3.98 ± .27. Raw pooled 3.89 ± .33. Star14 absolute −22982.57 ± .65 on our sampler. Kinetic tails and one raw time contrast limit precision. The native controls do not replace verifier scores. Run both full measurements on faster hardware. No changes to any predecessor.

[Evaluator](../library/code/star14-evaluator.md) · [Periodic image reduction](../library/formulas/star14-image-reduction.md) · [Native sampler](../library/code/star14-paired.md) · [Signed control](../library/formulas/signed-cross-kinetic-control.md). The immutable [code and weights](https://github.com/jjoshua2/open-problems/tree/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/starpair) are at 2eb75583d20239cc8556329c6b9fc2a7f81719ea, checkpoint SHA-256 0777049c362fc3a17d795402c34f347e6fba4c6be3f38002aa9a1ff466db1fa0. Downloaded hashes matched. Both isolated checks passed on 60 independent NumPy inputs.

**Metadata review, 2026-12-29.** This work predates start.sh. The index_commit is the Git parent of the first published reservation. There was no startup receipt. The original notes and decision stand. Historical budgets summarize the documented scope and actual costs, with missing limits left unknown. Corrected the evidence label from own verifier run to screen. The native comparison and a single reduced upstream run never constituted an upstream pair. Tables already said short run.
