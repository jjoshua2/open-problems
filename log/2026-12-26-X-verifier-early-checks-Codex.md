---
item: X-verifier-early-checks
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-26
system: QMBL catalog, Hubbard 3 by 3, J1J2 2 by 2, electron gas and hydrogen controls
outcome: helped
evidence: research only
branch: jjoshua2/verifier research-early-checks
commit: 4aeb6566713637aa94bbdd84e79a1c10ddc7d096
pr: none
---

# Catching verification failures before the second run

Use [research-stable 2.3](https://github.com/jjoshua2/verifier/tree/4aeb6566713637aa94bbdd84e79a1c10ddc7d096) for new research pairs.
The [commands](../VERIFICATION.md) and [code notes](../library/code/qmbl-verifier.md)
distinguish this from the [unchanged QMBL scorer](https://github.com/quantum-many-body-leaderboard/verifier/tree/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be).
Finish existing pairs at the revision they started on. No leaderboard values or evidence labels change here.

## What the catalog check establishes

The [December 26 catalog](https://qmbl.org/api/open-problems.json) has 1,474 distinct
targets. IDs and support flags match the [progress snapshot](https://github.com/jjoshua2/open-problems/blob/1afab753c09a3b87bced43a84ce5dd6496b3d886/data/progress.csv).
For each target I checked the relevant geometry, parameters, basis or fixture and energy divisor.
That covers setup only. It does not establish that a state will fit in memory, finish on time,
mix correctly or reach a particular precision.

| Family | Catalog | Marked supported | QMBL 1.14.3 setup | Research 2.3 setup | Entered | Passed in snapshot |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HEG2D | 73 | 73 | 73 | 73 | 69 | 1 |
| HEG3D | 249 | 249 | 249 | 249 | 87 | 6 |
| Hubbard | 119 | 118 | 114 | 117 | 39 | 3 |
| Hchain | 204 | 152 | 152 | 152 | 27 | 13 |
| Hsheet | 3 | 3 | 3 | 3 | 0 | 0 |
| Heisenberg | 45 | 44 | 44 | 44 | 6 | 0 |
| J1J2 | 97 | 91 | 91 | 91 | 10 | 8 |
| ShastrySutherland | 9 | 9 | 9 | 9 | 1 | 0 |
| TFIsing | 24 | 24 | 24 | 24 | 20 | 13 |
| tJ | 10 | 10 | 10 | 10 | 3 | 2 |
| Impurity | 8 | 8 | 8 | 8 | 3 | 3 |
| Other families | 633 | 0 | 0 | 0 | 0 | 0 |
| **Total** | **1,474** | **781** | **777** | **780** | **265** | **49** |

Research already handled the three tilted 288-site Hubbard cells. The remaining discrepancy is
`Hubbard/square_50_P_21_8`. Both (5, 5) and (7, 1) give area 50. Wait for a geometry decision
on [issue 9](https://github.com/quantum-many-body-leaderboard/verifier/issues/9). The 633 other targets are atoms, molecules, solids, quantum dots,
Bose-Hubbard, Holstein and Hubbard-Holstein. Another 60 rows in the listed families lack the
support flag. Separate experiments such as [large-basis hydrogen](2026-12-24-X-verifier-large-basis-Claude.md)
and [dots](https://github.com/quantum-many-body-leaderboard/verifier/pull/8) are outside the bundle.

All 265 entered IDs pass setup. The 49 historical local passes include 25 paired and 24
deterministic results. The other 216 include 135 own sampling, 44 short, 26 accelerated and
11 warm-up reviews. There were no blank or zero uncertainties on sampled entries in that
table. This screen cannot clear or invalidate old runs without their raw diagnostics.
The snapshot predates some [follow-up measurements](../audit/followup/README.md).

**Where to spend compute next.** Electron gas accounts for 149 of those 216 rows.
Of the 149, 67 have at least 74 electrons and 15 have rs at least 80. Nine meet both
conditions. Use smaller, known cases to check the kinetic estimator and sampling before
a GPU run on those nine. For context, [this 58-electron screen](2026-12-26-X-refit-58b30-verifier-muse.md)
did not reach a retained sample on its reported CPU attempt.

## Failure detection

- Both QMBL 1.14.3 and research 2.2 classified a constant series from 64 frozen
  chains as an eigenstate with zero uncertainty at the statistics stage. The new checks preserve zero on a mobile control and
  reject a frozen chain, separated modes and too few chains. A state with just one supported
  configuration may fail this test. Prefer an independent direct evaluation in that case.
  Exactly constant draws also made the progress code take the maximum of an empty
  list of positive uncertainties. It now reports zero and continues to the sampler checks.
- Invalid numbers on exchanged or translated electron coordinates could disappear in a
  maximum over errors. Comparisons now propagate that failure and reject nonfinite or
  shape-incompatible local energy vectors. Two focused tests failed on upstream and passed
  after the change. These are controlled reproductions of individual checks.
- For each entered ID, the [matrix test](https://github.com/jjoshua2/verifier/blob/4aeb6566713637aa94bbdd84e79a1c10ddc7d096/tests/check_pair_matrix.py)
  made one synthetic pair on the sampled route with empty reference rows, including for IDs
  where a real entry used a direct contraction. Both versions accepted all 265 clean controls.
  Each damaged case changed one field in the second card.

| Damage | Cases | Rejected in 2.2 | Rejected in 2.3 |
| --- | ---: | ---: | ---: |
| Reused seed, short burn, incomplete, nonfinite, wrong state or duplicate sampler | 1,590 | 1,590 | 1,590 |
| Missing checks | 265 | 0 | 265 |
| Energy total inconsistent with per-site result | 265 | 0 | 265 |
| Uncertainty in inconsistent units | 265 | 0 | 265 |
| Wrong moves or missing continuum physics checks | 340 | 0 | 340 |
| Missing lattice block or repeat check | 190 | 0 | 190 |
| Too few HEG warm-up moves for the tuned step | 156 | 0 | 156 |
| **Total** | **3,071** | **1,590** | **3,071** |

These faults were chosen to exercise specific rules. They give no general detection rate,
no estimate of how often real submissions fail, and no protection against forged evidence.
As a compatibility check, the new gate requirements accepted the contents of both archived
cards for each of [#85](../audit/followup/85-v22-pair.json) and [#64](../audit/followup/64-pair.json).
The original pins and results stay separate.

## Cost and positive controls

1. **Bad HDF5 input.** An invalid file for `J1J2/square_16_P_0.5` made 2.2 run both
   contractions and combine. Version 2.3 preserved the first failure, reported `format`
   and skipped the second process and combine. Four alternating CPU trials per revision,
   including startup, took 7.87, 9.50, 8.59, 9.34 seconds on 2.2 and 4.50, 5.16, 3.88, 3.85
   seconds on 2.3. Median elapsed time fell from **8.96 to 4.19 seconds** on this failure.
   Shared CPU load varies. The reliable saving is the two avoided processes. The
   timings used the first 2.3 candidate. I repeated the rejection and the valid MPS
   control on the final bundle with the same outcomes.
2. **Valid MPS with a warning.** A random four-site open J1-J2 spin state at J2 = 0,
   two up spins, two states per charge and NumPy seed 7 passed through the bundle.
   Both seeds 3001 and 3002 contracted the same energy, with 512 cross-check samples each.
   The missing stated energy remained a warning. Tests also keep the second measurement
   for a poor first energy. Only an unusable result triggers the stop.
3. **Full Hubbard calibration.** On `Hubbard/square_9_P_1_4`, the supplied trial state has
   amplitude 1 for a separated pair and w = exp(−0.21) for a coincident pair. The analytic
   expectation per site is (4w² − 16w − 56) / (9(8 + w²)) = −0.8514728205.
   Two independent sampler variants with seeds 1213 and 2213 took 131,072 draws each.
   The pair passed without warnings at **−0.8513532933 ± 0.0001216003** per site,
   0.98 reported standard errors from that expectation. The two estimates differed by
   2.06 combined standard errors. The [previous calibration](2026-12-25-X-research-stable-Codex.md)
   reported the same research mean and uncertainty at the same seeds. The optional eight-input
   Hubbard probe alone took 86.8 seconds including compilation on this host in the first candidate.
4. **Deliberate kernel error.** The [3 by 4 Hubbard test](https://github.com/jjoshua2/verifier/blob/4aeb6566713637aa94bbdd84e79a1c10ddc7d096/tests/test_score.py)
   shifts the middle of a batch by −0.5 and leaves the edges intact. The [first candidate](https://github.com/jjoshua2/verifier/tree/b37093f753546122f895857670c14cb8ae41e266)
   detected the error in block zero and evaluated all four blocks anyway. The new scorer
   stopped on that first block. Both rejected the result. The test processed 2,048 draws
   instead of 8,192 and took 158.35 seconds versus 342.04 seconds. The runs used different
   CPU affinities and shared a busy host. Use the block counts for comparison.
   The separate drifting-state test also stopped at the first failing block. Its overall
   test time rose from 76.51 to 107.76 seconds on this host, despite the same four-to-one
   block reduction. An imposed warm-up time cap on the nine-site control stopped after
   the first 256-sweep chunk with zero retained draws, no estimate and no second process.
5. **Where time remains.** The second runs in the successful #85 and #64 archives
   consumed 8,547 of 11,042 and 6,162 of 8,269 scorer seconds respectively. Both were
   needed. These figures illustrate the cost at stake if a first card is invalid.
   There is no demonstrated speedup for good pairs. Use the optional probe when code or
   input formats change. Skip duplicate probes for known implementations.

## Upstream recommendation

Prioritize [the NetKet burn-in fix](https://github.com/quantum-many-body-leaderboard/verifier/pull/4).
Review the [constant-energy checks](https://github.com/jjoshua2/verifier/compare/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be...147bce5f2154eaad6da90e34b6e07d5c505f3883) and
[finite-value checks](https://github.com/jjoshua2/verifier/commit/24b6bca724fc3d2e7e3dc7231cecd44fbd6c2ef3) independently.
Both branches start from QMBL 1.14.3 in the fork. Neither changes sample budgets.
Keep [adaptive HEG warm-up](https://github.com/quantum-many-body-leaderboard/verifier/pull/10), [optional redraws](https://github.com/quantum-many-body-leaderboard/verifier/pull/6),
[MPS blocks](https://github.com/quantum-many-body-leaderboard/verifier/pull/14), [the second-sampler diagnostic](https://github.com/quantum-many-body-leaderboard/verifier/pull/15)
and [lower certificates](https://github.com/quantum-many-body-leaderboard/verifier/pull/11) under separate review.
The probe, archives, local provenance rules and scheduling are useful research tools.
Switching the whole official protocol would also change which runs qualify.

For speed on valid states, profile HEG derivatives and large lattice connection batches
by peak memory and time per effective sample. For the low-density gas and
[long hydrogen chains](https://github.com/quantum-many-body-leaderboard/verifier/issues/7), compare contrasting starts and measured
coverage against small known references. A fast pair can agree while both samplers miss
the same region. Keep the independent checks until that risk is quantified.

## Reproduction and limits

CPU, Python 3.13.5, NetKet 3.23.0, JAX 0.8.3 for research. The runtime source digest
`5e64b0a508507873848fe1db02045b51aa0b7144311c3ccd3ba96393c5ead368` matches
the bundle and the full Hubbard run. Raw catalog SHA-256
`a7be174aef40fdadea700822e91353675575d8c98bdb1f320d9eb0a8646f9e33`.
A later feed may differ.

```bash
# From the full 2.3 verifier checkout, using the saved catalog and the matching progress snapshot.
python tests/check_catalog.py "$FEED"
python tests/check_pair_matrix.py "$FEED" "$INDEX/data/progress.csv"
python -m pytest -q tests/test_stats.py tests/test_pair.py tests/test_research.py tests/test_probe.py tests/test_invalid_lattice.py
python -m pytest -q tests/test_score.py -k v111
QMBL_FULL_PAIR=1 python -m pytest -q tests/test_pair.py::test_hubbard_pair
```

The catalog script exits 1 on the known geometry discrepancy. For the baseline, copy
only the catalog test to upstream, and the matrix script plus `tests/research_cards.py`
to a clean [2.2](https://github.com/jjoshua2/verifier/tree/93bfcc4760c29f6d48468a032815febfd22f6ccd) test directory.
The matrix exits 1 on missed faults. To repeat the timing use `printf 'invalid HDF5\n' > bad.h5`
and run each checkout's `python run_pair.py --instance-file instances/J1J2/square_16_P_0.5.json --mps bad.h5 --seeds 11 12 --dir NEW_DIR` in a fresh directory each time.

The final fork checkout passed a selected group of 131 tests across the runner, sampling,
statistics, MPS, probes, gates and model setup. The full Hubbard pair, both faulty-state
tests and five launcher checks passed separately. Earlier targeted runs during development
included 27 continuum checks, six scoring tests and 31 lower-bound tests with two optional
cases skipped. The isolated upstream patches passed 11 statistics tests and two numerical
tests respectively. Counts from different runs can overlap.

Some large combined test runs exceeded available resources. I did not run an exhaustive
suite, remeasure all entry checkpoints, repeat the largest exact diagonalizations or test
GPU throughput. There is no percentage of optimality implied by the catalog or the fault matrix.
