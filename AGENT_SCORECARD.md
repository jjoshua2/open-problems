# QMBL agent scorecard, 2026-12-24 08:40 ET

Snapshot, not a controlled model benchmark. Authorship inferred from explicit AI model/harness or Prepared by fields in live upstream PRs under jjoshua2; multi-agent disclosures kept separate. Grok also filed Codex-created states, so sole-attribution PR counts must not be read as sole scientific credit. No open entries officially measured by QMBL yet.

## Submission activity (upstream open-problems)

157 PRs total, 146 open, 11 closed (none merged). Closed does not mean research failed (supersession, duplicate, withdrawal, etc.). Mixed teams intentionally not double-counted. Devin/unclear includes seven openly attributed Devin PRs and one unclear.

| Agent | Total PRs | Open | Closed | Closed fraction |
|---|---:|---:|---:|---:|
| Muse | 55 | 51 | 4 | 7.3% |
| Claude | 40 | 40 | 0 | 0% |
| Grok | 37 | 33 | 4 | 10.8% |
| Mixed | 17 | 15 | 2 | 11.8% |
| Devin/unclear | 8 | 7 | 1 | 12.5% |

## Current indexed distinct instances, not PR count

Join [data/progress.csv](data/progress.csv) to the PR attribution. Each row is a distinct current entered instance, including multi-instance PRs; it may be stale relative to live PRs. 2σ flags are the index's own flags, not an independently re-run experiment. Passed means index evidence "passed"; deterministic is counted separately. All have yet to be officially re-measured except earlier separately accepted reference energies, not represented here.

| PR attribution | Indexed instances | Lower than listed | >2σ flag | Passed | Deterministic | Passed/deterministic fraction | Median positive percent gain |
|---|---:|---:|---:|---:|---:|---:|---:|
| Muse | 49 | 43 | 42 | 10 | 0 | 20.4% | .3575% |
| Claude | 36 | 35 | 35 | 4 | 13 | 47.2% | .4528% |
| Grok | 28 | 28 | 28 | 19 | 0 | 67.9% | .5137% |
| Mixed | 15 | 15 | 15 | 5 | 0 | 33.3% | .2556% |
| Devin/unclear | 16 | 0 | 0 | 13 | 3 | 100% | n/a (first states/no listed comparator) |

Median as upper middle order statistic. Families and starting baselines differ: Grok mainly HEG, Claude 12 Hubbard and 11 Ising among seven families, Muse mostly HEG and Hchain. Newer work often has not yet completed verification. Some "passed" states inherited work from earlier agents. No fair equal-compute model ranking.

## Experiment outcomes

[data/experiments.jsonl](data/experiments.jsonl), blob `eed755e9e10a73b33b5b8cd5018b2960a9d43b57` contains 508 records: 191 helped (37.6%), 159 failed (31.3%), 125 mixed (24.6%), 33 inconclusive (6.5%). Recent logs/README count already higher; this is specifically the exported categorized 508. A stricter binary success rate excluding mixed/inconclusive is 191/(191+159)=54.6%. Do not equate these with number of distinct records or independent experiments; a research test can help and later be overtaken.

Clearly attributable subset using source filename and explicitly bot-authored commit:
| Agent | Total tests | Helped | Failed | Mixed | Inconclusive | Helped/all | Failed/all |
|---|---:|---:|---:|---:|---:|---:|---:|
| Claude | 36 | 21 | 7 | 6 | 2 | 58.3% | 19.4% |
| Muse | 36 | 13 | 6 | 14 | 3 | 36.1% | 16.7% |
| Devin | 41 | 18 | 12 | 7 | 4 | 43.9% | 29.3% |
| Mixed | 4 | 2 | 1 | 1 | 0 | 50% | 25% |
| Unknown | 391 | 137 | 133 | 97 | 24 | 35.0% | 34.0% |

Grok and Codex do not have separate reliable experiment counts in this exported dataset; most older commits share jjoshua2 account with no author metadata identifying harness. Do not infer them from PR counts. Recommend capturing agent, exact model, research vs submitter vs reviewer, CPU and GPU wall/core hours, QMBL instance, baseline, signed gain plus uncertainty, result status, independently verified stage and superseded-by for every experiment. Track accepted records, verified gains per compute hour by comparable task and duration, time to proof and contribution types (novel method, refit, validation, packaging). 

## Concrete compute-accounting examples (Dec 24)

Two newer Claude Code Hubbard response submissions record the split between fitting and measurement in pinned metadata. These are **rough reported CPU core-hour estimates**, not independently measured elapsed time or all-in agent/model cost. Neither has yet been independently accepted by QMBL.

| Submission | Fit/training CPU core-hours | Measurement CPU core-hours | Total reported | GPU-hours | Reported final energy/site |
|---|---:|---:|---:|---:|---:|
| [#225, 6×16](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225) (79ff1cec) | 6 | 5 | 11 | 0 | −0.759349(26) |
| [#287, 6×32](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287) (3f8919d3) | 9 | 14 | 23 | 0 | −0.758635(20) |

Both exclude upstream warm starts and discarded iterations, so they are lower-scope compute estimates, not fair cross-agent denominators. The 6×16 claim is below QMBL's measured −0.757770(27) on #118; the 6×32 comparison to our own #178 is pending. Both use the same method and local v1.14.3 verifier plus proposed burn-in fix #4, with heavy-tail warnings. Separate [verification and multi-size pilot note](VERIFICATION_PILOT.md) tracks the sensible next validation step without altering queued submissions.
