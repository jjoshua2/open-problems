# What the full-budget labels actually cover

December 29, 2026 · [review baseline](https://github.com/jjoshua2/open-problems/tree/56e3b50833f42e8a9021019e44d54133c2062a48) · evidence review only

Two inventories answer different questions. The **32 experiment summaries** group related work, sometimes across dozens of cells. The **37 submission rows** are every entry then tagged `full x2`. They overlap. Never add the two counts or use either as a record count. Only QMBL establishes official measurements.

## The 32 flags

**December 30 retrospective at [d729eab0](https://github.com/jjoshua2/open-problems/tree/d729eab0df55be6d674bdb8a65ef50e6db536239).**
Two more [source edits](reviews.csv) were checked against the prior blobs.
[E-293](../../log/2026-12-24-X-q15-checks-232-274-CLAUDE.md) now reports
**nine of twelve** accelerated comparisons complete. The plain state
at 274 electrons and rs 40 gave −17605.58 ± 0.17 µHa/e. Both runs warn
on R-hat and modes. The same protocol used 32 kinetic checks. See the
[spin review](../../log/2026-12-30-X-fcc-spin-evidence-Codex.md) before
reusing the separate rounds entry. Three plain cases remain incomplete.
[E-439](../../log/2026-12-25-X-q15-checks-181-CLAUDE.md) gained the PR
header #481 through #487 only. This is a review of reported results.
Both protocol classifications remain unchanged.

**December 30 retrospective at [85d9b53a](https://github.com/jjoshua2/open-problems/tree/85d9b53a177b697b99089a5bbabbc898ce6d6fce).**
[E-465](../../log/2026-12-25-X-tj-6x16-sampled-Claude.md) moved from
one accelerated run to two. The [archived cards and contraction](https://github.com/jjoshua2/open-problems/tree/c8d48c22ae427a7ec625136444b754f6eaec7784/research/tj-cylinder-mps/logs)
agree with the updated summary. The first and second samplers used 601
and 602, both after 256 burn sweeps, both with 131,072 samples and
state tag `9e1dd5ba171278e2`. Every measurement field in the combined
report matches its card. Both warn on tails (2.76 and 2.92). The
combined −0.54747536 per site is 1.97 nominal errors above the archived
contraction at −0.54749477. The state used a compiled implementation
and the warm-up fix. No new independent run was made for this review.

**December 30 retrospective at [7daa6103](https://github.com/jjoshua2/open-problems/tree/7daa61031e898790158a372739431e0e563a907b).**
The [two source edits](reviews.csv) across the 98 logs add no independent measurements.
[E-293](../../log/2026-12-24-X-q15-checks-232-274-CLAUDE.md) released four
unfinished plain 274-electron cells. At rs 50 only the first run finished,
rs 60 has 8,192 samples and rs 40 and 70 never started. The eight completed
comparisons still used accelerated kernels and 32 kinetic checks. Check
[the separate rounds claim](../../claims/X-rounds-fcc-strict-recheck.md)
before assigning any retries. The sole change in the rs 30 source for E-420
links [#648](https://github.com/quantum-many-body-leaderboard/open-problems/pull/648),
which is still in review. Keep both protocol labels and all warnings.

**December 29 recheck at [499c0cf1](https://github.com/jjoshua2/open-problems/tree/499c0cf100d0e41b05c3b3b196a372d846da8ed9).**
All 98 distinct log blobs matched the latest review. This checks source drift only.
See the [trained gas follow-up](../trained-gas/README.md) before treating timing estimates or
shared forward Laplacians as independent verification.

**Follow-up at [465545cd](https://github.com/jjoshua2/open-problems/tree/465545cdb6376462ed9367e1b08d46abdb6c86e6).** Reviewed five edited sources across four summaries. No protocol category or reported energy changed. E-398 used two patched samplers per cell, including block saves. E-450 still has only the first patched sampler. E-419 confirms eight comparison samples per accelerated run at rs 5 and 10. In E-420 the rs 30 comparison now also reports 16 ordinary and four compressed inputs. The other densities retain their own coverage. See the [review history](reviews.csv).

The [source inventory](sources.csv) records 98 distinct logs across 99 citations. E-290 and E-291 share one. I compared each pinned Git blob with the review snapshot. Seven changed. I read the final updates, separated budget from evaluator and sampler coverage, and retained the earlier source pins. The audit describes the available reports. I did not rerun any simulations.

| Evidence at review | Summaries | IDs |
|---|---:|---|
| Two accelerated runs on the reported main comparisons | 15 | E-290, 291, 292, 367, 369, 378, 380, 395, 417, 418, 419, 429, 430, 439, 465 |
| Different coverage by cell, state or run | 7 | E-293, 382, 420, 428, 443, 445 and V-137 |
| One accelerated run | 2 | E-436, 473 |
| One full local verifier run per cell | 2 | E-269, 442 |
| Both samplers, patched burn-in | 1 | E-398 |
| First sampler twice | 1 | E-402 |
| One patched run | 1 | E-450 |
| Reuse of prior measurements | 1 | E-440 |
| Collections of attempts | 2 | E-488, 489 |

**None of these summaries alone establishes a new full pair with the unchanged scorer.** Treat a second run, two distinct sampler variants, and the implementation used for each as separate facts. The historical substring search selected this set for review. It gives no estimate of the fraction of all measurements that are reliable.

- [E-293](../../log/2026-12-24-X-q15-checks-232-274-CLAUDE.md) went from one to nine completed accelerated comparisons out of twelve. The remaining three are all at 274 electrons.
- [E-398](../../log/2026-12-24-X-hubbard-response-6x48-dilute-CLAUDE.md) finished the second sampler for both Hubbard fillings. Each second run warned on modes. The first and second estimates differ by 0.53 and 0.36 combined SE, respectively, using the rounded per-site uncertainties. Do not start the old unfinished runs again.
- [E-420](../../log/2026-12-25-X-pair-motion-114b30-CLAUDE.md) at 114 electrons and rs 30 now has two accelerated runs at −31959.84 ± 0.12 µHa/e combined. That challenger has different weights from the historical #538. Check mixing and hash identity before spending time on a standard pair. The rs 50 warm-up issue is separate.
- [E-436](../../log/2026-12-25-X-gas-crystals-3d-Claude.md) lists four rows from two samples. Each density reuses one state across the two spin sectors.
- [E-442](../../log/2026-12-27-X-sc14-dense-records-muse.md) packaged six measurements from E-270. E-445 similarly reuses the rs 1 check from E-279. Publication activity adds no independent samples.

### Two misleading totals

**E-488** includes 38 documents. Exclude the policy note. Of the remaining 37, 34 report an update and three describe unresolved attempts. Of the 34, five used reduced runs and one a single full run. The other 28 reused two first-sampler cards. Both seeds occur in 22 logs. For six more, I matched the cited Q-04 case and its printed combined energy and uncertainty. These weaker matches flag reuse and cannot establish identical weights. Twenty-seven combinations have C++ tags on both cards. The [42-electron combination](../../data/Q-04-42b50/entry.json) has no such tag. Its variants still read first and first. The separate check mentioned in the #52 log is outside its cited combination.

**E-489** includes 20 unresolved logs, a metadata review for #22, a [reduced second run](../../log/2026-12-27-X-pair24-249-approved-muse.md) for #249 and a diagnostic for #359. Several logs cover multiple attempts. A stopped sampler says nothing about the merit of the state.

## The 37 entry rows

The [submission inventory](entries.csv) links to the pinned README for each row across 34 upstream PRs and records its metadata blob. I matched all 37 submitted energies and uncertainties to those files. The table classifies the estimate behind the displayed check. A hash of the documentation identifies the source of the claim. It does not attest to the code that ran.

| Label for new entries | Count | What the evidence supports | Upstream PRs |
|---|---:|---|---|
| `upstream pair` | 7 | Both full samplers reported with unchanged local scoring code | 536, 541, 542, 589–592 |
| `patched pair` | 5 | Both full samplers with the lattice burn-in fix | 221, 222, 225, 287, 399 |
| `patched two seeds` | 13 | Modified scoring or cross-check code, separate checks retained | 89 (four chains), 390–398 |
| `patched first twice` | 6 | Two default-sampler seeds with modified code | 197, 220, 282, 286, 377, 384 |
| `first twice` | 4 | Two first-sampler seeds for the quoted number | 44, 49, 51, 539 |
| `two seeds unknown` | 1 | Two full runs reported, sampler variants unspecified | 90 |
| `short failed` | 1 | The quoted short run failed a gate. A later check appears under #539 | 20 |

The seven full unchanged pairs are all hydrogen chains. This is a documentation count for this subset of the December 28 snapshot. It excludes later checks, other labels, deterministic results and QMBL's own decisions.

- **#51** quotes [two first runs](../../data/Q-04-3d14-rs40/entry.json). The [separate pair](../../data/Q-04-3d14-rs40/entry-second.json) includes the second sampler and reuses seed 731374921. These combinations share data. The map also labels the archived first-sampler combinations at rs 50, 60 and 90 separately from subsequent evidence. QMBL status takes priority. Never average them as independent confirmations.
- **#20 and #539** refer to the same state. #20 still quotes its failed 4,096-sample run. #539 uses the later Q-04 two-seed result. **#90** is a plane-wave state. The shorter run on a different fcc state belongs to another entry.
- **#89, #392 and #395** document other sampler checks outside their quoted two-seed estimates. **#282** quotes own sampling, with a distinct patched check displayed separately. Its map row uses that check.

## Recheck and extend

Run these in the index worktree.

```sh
python3 library/triage.py --budget
python3 library/triage.py --budget --json
python3 library/triage.py E-398
python3 library/triage.py --audit
python3 library/audit_evidence.py
python3 -m unittest discover -s library -p 'test_*triage*.py'
```

Each `budget_audit` in [experiments.jsonl](../../data/experiments.jsonl) has a date, revision and scope. Source links in the export include pinned versions and changed follow-ups. For later reviews, keep the original snapshot intact. Read the diff and append a row to [reviews.csv](reviews.csv) with the previous reviewed blob, new commit, new blob and decision. Use `git rev-parse REVISION:log/FILENAME.md` to get the blob ID. Triage checks the review sequence and flags subsequent edits or missing logs. Check the current entry, code and checkpoint separately.

For new entries record sampler variants, evaluator revision, samples completed, seeds, warnings and scorecards. Reserve `passed` in [our-results.csv](../../data/our-results.csv) for full unchanged local pairs. Keep `deterministic` for exact contractions. The [map](../../README.md) classifies one value per cell. The [entry table](../../RESULTS.md) can include several PRs per cell. A label change alone never changes an energy or the official measurement status.
