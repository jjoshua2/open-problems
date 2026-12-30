# Joint BCC refit and constrained FCC retry

[Reproduce all three tests](REPLAY.md) · [Earlier transfer and failure](../gas-transfer/README.md) ·
[Compiler checks](../gas-transfer/COMPILER.md)

Gains are **original energy minus trial energy in µHa per electron**.
Positive means lower energy. Errors use a jackknife over entire chains.
Shared adaptation, slow modes and rare events can make these errors too
small. Each comparison uses the same positions for both states. No
evaluation samples were trimmed. These are paired research estimates.
Neither submission was edited.

**Follow-up.** The [longer BCC pilot](../gas-order/README.md#bcc-64)
and [robust FCC fit](../gas-order/README.md#fcc-136) test the proposals
below. The original budgets and decisions on this page are unchanged.

## BCC 64

**At rs 100, the new round showed a small gain in both tests. Neither
cleared the threshold for replacing the parent.**
We used all 12,288 positions from the earlier [transfer](../gas-transfer/README.md#bcc-64)
only for training. The [fit](bcc/train100.json) used the same chain folds,
regularization search and targets for three trials. All passed the
[packaged checks](bcc/check-joint.json) before testing on new chains.
Each fit is locked by SHA-256.

| [First test](bcc/bcc.json) on 12,288 fresh positions from [#457](https://github.com/quantum-many-body-leaderboard/open-problems/pull/457) | Coefficients changed | Gain |
|---|---:|---:|
| Refit motion and amplitude of round three | 165 | +0.00112 ± 0.00097 |
| Add motion alone in round four | 120 | +0.04021 ± 0.02115 |
| Add motion and amplitude in round four | 165 | +0.07574 ± 0.02607 |

The direct contrast with the matched refit was +0.07462 ± 0.02581.
Compared with motion alone the joint fit gained +0.03553 ± 0.01851.
The latter is weak evidence for refitting the two terms together.
The experiment cannot isolate amplitude alone. The fit also changed
the motion coefficients.

The [first test](../../log/2026-12-30-X-bcc64-joint100-Codex.md) reached
2.91 chain errors against the original, below the required three.
The gain was +0.10676 ± 0.03673 from ordered starts and +0.04513 ± 0.03679
from uniform starts. The first and second halves gave +0.04285 ± 0.03455
and +0.10856 ± 0.03876. The joint fit had signed overlap 0.99814 on
training data and 0.99820 on test data, with no relative sign changes.
Weight counts were 12,125 and 12,130, with largest weights of 0.0126%
and 0.0113%. The [most extreme observations](bcc/stress.json) passed x64 checks.

**Independent check.** We [fixed the same weights](../../claims/X-bcc64-reverse100.md)
after the first test and drew from the joint state directly. This tests
whether the result depends on which state generated the observations.
The [second test](bcc/direct.json) uses 20,480 different positions.
We keep its decision separate from the first and do not combine errors.

| Gain against #457 | [Original sampled](bcc/bcc.json) | [Joint fit sampled](bcc/direct.json) |
|---|---:|---:|
| All observations | +0.07574 ± 0.02607 | +0.04476 ± 0.02556 |
| Ordered starts | +0.10676 ± 0.03673 | +0.01987 ± 0.03614 |
| Uniform starts | +0.04513 ± 0.03679 | +0.06899 ± 0.03605 |
| Signed Hermiticity diagnostic only | +0.04118 ± 0.01765 | +0.00129 ± 0.02079 |

**Neither test cleared three errors.** The [independent check](../../log/2026-12-30-X-bcc64-reverse100-Codex.md)
reached 1.75. Both start groups still favored the joint fit, but which
group gained more reversed. Neither group provides a stable explanation.
The parent on the reverse sample had signed overlap 0.99815, zero relative
sign changes and a largest weight of 0.0255%. Its effective weight count
was 20,130 of 20,480. The independent signed diagnostic is near zero.
The combined run warned about mixing and modes. Keep the warnings and
the [extreme checks](bcc/stress-direct.json) with the estimates.

Keep #457 unchanged. Archive the [joint weights](bcc/joint.npz) as a
control. For a new test, first check whether lattice order and the
paired energy difference settle together on longer, separate pilot chains
from both starts. Require stable mixing and a fixed budget large enough
to resolve a 0.03 µHa/e difference before repeating this comparison.
Do not promote the training forecast or continue either bank.

## FCC 136

**The constrained trial passes the numerical checks at rs 30. Its energy
gain is unresolved.** The old coefficients nearly cancelled the constant
and the other contributions in the pair factor on the compressed input.
Small numerical differences then mattered greatly for derivatives. This
is separate from the [compiler problem](../gas-transfer/COMPILER.md).
The earlier trial still fails. We have no basis for choosing one of its
two conflicting kinetic values as correct.

[The new solver](bounded.py) bounds the signed ratio of trial to parent
wavefunctions on the 160 original training rows. It checks both overall
movement and the largest individual change. It rejects high cancellation
on the fixed probes before spending another sample. No previously held-out
positions entered the objective. [Replay details](REPLAY.md#what-is-fixed)
include all thresholds.

| [Fit and fixed input](fcc/bounded.json) | [Old trial](../gas-transfer/fcc/check-refit.json) | [Bounded trial](fcc/check-refit.json) |
|---|---:|---:|
| Signed overlap on training rows | −0.08338 | 0.99956 |
| Largest share of training weight | 39.35% | 0.807% |
| Effective weight count out of 160 | 6.02 | 159.42 |
| Sum of absolute contributions divided by absolute net value, compressed pair | 20,938 | 22.58 |
| Absolute local energy discrepancy, µHa/e | 0.001763 | 4.72 × 10⁻⁹ |
| Absolute gradient kinetic discrepancy, µHa/e | 3.262 | 3.36 × 10⁻⁸ |

The energy tolerance stayed at 0.0001 µHa/e. The gradient kinetic value
itself went from about 180 million to 28,755 µHa/e on that input.
The new state passed all three original probes. The largest cancellation
ratio on [fresh rows](fcc/fcc.json) was 105.93 for the trial and 99.03
for [#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465).
Independent x64 calculations agreed on both states at the highest
cancellation and the [most influential observation](fcc/stress.json).

The [fixed retry](../../log/2026-12-30-X-fcc136-bounded-Codex.md) gave
**+0.04336 ± 0.17378 nominal** on 24 new chains of 64 observations.
The gain needed to exceed 0.5 and three chain errors. The signed overlap
was 0.99971, the largest normalized weight was 0.116% and the effective
weight count was 1,532 of 1,536 with no sign changes. Those counts
measure concentration only. They ignore correlation and the size of
individual energy contributions.

The first half gave −0.074 ± 0.299 and the second +0.166 ± 0.132.
Dropping one chain could move the estimate by 0.128. The estimated tail
indices for energy and paired influence were 1.75 and 1.46. Treat the
nominal errors as unreliable. Keep the numerical guard. Before a larger
trial, require a direction that predicts a useful gain on separate
training folds and stays stable when each influential training chain is
left out. The different polarization transfer and [184-electron verifier
pair](../trained-gas/README.md#production-status) remain separate.
