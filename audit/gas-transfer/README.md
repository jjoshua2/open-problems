# Does the fourth BCC round transfer?

**Keep the fitted fourth round at rs 80. Copying it to rs 100 missed
the research threshold.** The new test also explains why the
[FCC 136 refit](#fcc-136) needs a different fit. No result on this page
is a verifier pair, record or reason to update a queued entry.

[Replay and inputs](REPLAY.md) · [Build regression](COMPILER.md) ·
[BCC log](../../log/2026-12-30-X-bcc64-fourth-transfer-Codex.md) ·
[FCC log](../../log/2026-12-30-X-fcc136-lift-recheck-Codex.md)

**Follow-up.** See the [joint rs 100 fit and reverse test](../gas-refit/README.md#bcc-64)
and [constrained FCC retry](../gas-refit/README.md#fcc-136). The results
below describe the original transfer and unrestricted fit.

## BCC 64

All gains are **parent minus trial in µHa per electron**. Positive lowers the
energy. Each ± is a delete-one-chain jackknife error with the reweighting
normalization computed again after each deletion. Each column uses a single
set of shared configurations. Differences between trials use the joint
jackknife. The errors are nominal where tails are heavy.

| Fourth-round comparison | [rs 80, original held-out chains](bcc/summary80.json) | [rs 100, new chains](bcc/summary100.json) |
|---|---:|---:|
| Both changes, primary test | +0.1125 ± 0.0420 | +0.0284 ± 0.0163 |
| Amplitude alone | −0.0220 ± 0.0412 | +0.0210 ± 0.0162 |
| Motion alone | +0.1164 ± 0.0555 | −0.0118 ± 0.0216 |
| Adding amplitude after motion | −0.0038 ± 0.0447 | +0.0402 ± 0.0176 |
| Adding motion after amplitude | +0.1346 ± 0.0520 | +0.0074 ± 0.0198 |
| Joint gain minus the two individual gains | +0.0182 ± 0.0055 | +0.0192 ± 0.0024 |

**At rs 80** the motion terms carry most of the apparent improvement.
Their isolated result has a Hill tail estimate of 1.99. It would be
premature to drop amplitude. The 6,144 positions are the original odd
chains from [#71](https://github.com/jjoshua2/open-problems/pull/71).
Count that screen once. The separate, stronger test is the
[fresh reverse comparison](../bcc64/README.md#fresh-result-on-the-frozen-fourth-round)
of the full round against #431 on 16,384 positions, +0.1135 ± 0.0294.

**At rs 100** the [frozen transfer](../../claims/X-bcc64-fourth-transfer.md)
had to exceed 0.03 and three chain errors with a positive sign in each
start group. It reached 1.75 errors. Gains by start were +0.0145 ± 0.0219
(ordered) and +0.0420 ± 0.0242 (uniform). The first half gave +0.0466 ± 0.0236
and the second +0.0102 ± 0.0210. The signed Hermiticity diagnostic gave
+0.0449 ± 0.0069. It cannot replace the prespecified raw comparison.
The full trial has 99.76% effective weight fraction, no sign changes, a
2.73 tail estimate on the paired influence and at most 0.0049 change on
deleting a chain. Shared step adaptation and slow modes still matter.

**Motivation for the follow-up.** Both densities show a similar extra gain when the terms
are combined. The interaction estimates have tail indices 1.75 and 1.51,
so the nominal significance is unreliable. Treat this as a hypothesis.
The [rs 100 follow-up](../gas-refit/README.md#bcc-64) tested both groups
against a matched three-round refit and a motion-only control.
Do not promote the copied weights or pool balanced and polarized entries.

### What the comparison holds fixed

The [donor](../bcc64/fourth.npz) supplies only the final round, including
its centering vector. The first three rounds, contact, orbitals and global
order of each parent stay fixed. The amplitude trial zeros the six move
arrays `e E B C A L`. The motion trial zeros `u H V W`. The extra order
coefficients are zero. The all-zero extension reproduces the parent.
The archived [combined](bcc/full.npz), [amplitude](bcc/amplitude.npz)
and [motion](bcc/move.npz) files are for rs 100.

The new parent averaged −7696.284 ± 0.126 across 12,288 samples,
0.70 combined errors from [#457](https://github.com/quantum-many-body-leaderboard/open-problems/pull/457)
at −7696.383 ± 0.063. The starts differed by 1.15 errors and the two
kinetic estimates by 1.15. Their squared density-wave order means were
0.1522 and 0.1539. The combined report warns on mixing (R-hat 1.0211),
effective sample size and modes. The ordered subset also warns on tails.
The parent already accounts for the large gap to the indexed listing
of −7680.3 ± 0.2. The new experiment measures only the incremental change.

### Why one energy pass can be skipped

At identical positions, write P for the parent, B for both changes,
M for motion only and A for amplitude only. Here
`log|A| = log|P| + log|B| − log|M|`. The sum of local kinetic energy
and the positive gradient estimator is proportional to the Laplacian of
the log amplitude, which is linear. Combine those sums with the same
signs, subtract the directly computed gradient estimator for A and add
the common potential. This shortcut depends on the final-round structure.

[The implementation](factor.py) checks the identity and signs on every
position, and recomputes A directly at regular and extreme positions in
every block. All 212 direct checks agreed within 3.5 × 10⁻¹¹ µHa/e.
At rs 100 the gradient and reconstruction took 97 s plus 19 s for direct
checks. A full motion-only pass took 1,254 s. These are different parts of
a shared-CPU experiment. The verifier and its independent checks are unchanged.

## FCC 136

The [E-437](../../log/2026-12-25-X-rounds-fcc-liquids-CLAUDE.md) idea
changes 12 coefficients governing paired excitations of opposite spins.
The [fixed test](../../claims/X-fcc136-lift-recheck.md) used rs 30, 85 up
and 51 down. It retained all rows and made one regularized fit. The
[control](fcc/control.json) gave −22657.74 ± 4.93 vs
[#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465)
at −22654.98 ± 0.63. It passed kinetic consistency and warned on chain
count, mixing, effective sample size, tails and modes.

| [Diagnostic](fcc/summary30.json) | 160 fit observations | 512 separate test observations |
|---|---:|---:|
| Apparent gain, µHa/e | +1047.66 | −22.26 ± 16.14 |
| Effective weight count | 6.0 | 39.0 |
| Largest normalized weight | 39.4% | 11.6% |
| Signed overlap | −0.083 | −0.043 |
| Relative sign changes | 80 | 251 |

**The fitted state also failed an independent numerical check.** On the
compressed-pair input the [packaged x64 comparison](fcc/check-refit.json)
missed the absolute 0.0001 µHa/e limit. Differences were 0.00176 for
local energy and 3.262 for the gradient kinetic estimator. The strict
engine gave about 1.80 × 10⁸ µHa/e for that estimator on this one
configuration. The signs matched and the two other probes passed. This is
a diagnostic failure. Neither evaluator is established as exact there.
The apparent test loss cannot support a physics verdict.

**Stop this unbounded step. Keep the lift idea open.** One configuration
accounted for 39% of the fitted norm. This was visible from the fit alone.
On the test bank one chain could change the estimate by 12.35 µHa/e.
The raw influence tail estimate was 1.13. The nominal error is unreliable.
The signed diagnostic was −14.15 ± 24.16. Weight counts use
`1 / sum(normalized_weight²)` before accounting for serial correlation.

The [bounded retry](../gas-refit/README.md#fcc-136) resolved the
compressed-pair discrepancy for a new fit. It used separate chains
from the frozen candidate and kept the original test data out of the fit.
The polarization transfer and capped 184-electron pair remain separate.
