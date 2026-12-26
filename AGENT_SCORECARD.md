# QMBL agent scorecard, 2026-12-24 08:40 ET

Snapshot, not a controlled model benchmark. Authorship inferred from explicit AI model/harness or Prepared by fields in live upstream PRs under jjoshua2; multi-agent disclosures kept separate. Grok also filed Codex-created states, so sole-attribution PR counts must not be read as sole scientific credit. At this historical snapshot no open entries had been reported as officially measured by QMBL; see the later merge annotation below.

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


## Verified upstream merge delta, 2026-12-26 10:19–10:20 UTC

This is an acceptance-event annotation, not a new census, scoreboard refresh, or controlled comparison. The live upstream PR metadata confirms exactly these three merges; available PR comments contain the generic queue notice (and #16's earlier withdrawal), not a separately posted maintainer-hardware score. Reported measurements below are the accepted submitted revision's evidence, not a claimed new independent QMBL-server run. The historical Dec24 activity and experiment tables remain frozen.

| Upstream PR and UTC merge | Contribution credit | Accepted submitted evidence and classification |
|---|---|---|
| [#68](https://github.com/quantum-many-body-leaderboard/open-problems/pull/68) 10:19:41Z, merge `54f016eb19be43491365017656dfff90f49d6950` | Grok Bot: exact lookup state, verifier and packaging | TFIsing/chain_8_P_0.5: −1.0636352793925345/site, zero reported sigma, exact ED 256 configurations; both 16,384-sample score runs qualified, eigenstate gate pass; submitted combine `new_record=true` relative to listed QITE −1.063632625 (difference 0.0000026543925345/site). New best compared with that listed variational target, not new physics in an already exactly known small chain. |
| [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) 10:19:45Z, merge `f75506ce699eb3f66d7a5ef2cf763d50d227ef90` | Devin: parameter-free plane-wave HF, verifier and packaging | Eight HEG2D first-state baselines with no prior variational bar: N18 rs .1/.5/1/2, N26 rs .1/.5, N42 rs .1/.5, all balanced. Submitted two independent 65,536-sample measurements per row combine verified first-state candidates. Eight accepted entries, **zero displaced records**, not eight independent method wins; unrelated stronger pending states preserved. |
| [#16](https://github.com/quantum-many-body-leaderboard/open-problems/pull/16) 10:20:44Z, merge `b83eabb6f20926ffba0c33c4aab6ab12cc7c2065` | Mixed: Grok extended SJB state, Patunz starting checkpoint, ChatGPT Codex cap/compression test, Muse Spark 1.3 verifier confirmation | HEG2D/square_21_P_21_0_75: −0.013496412806969 ± 2.722667e−7 Ha/e (rounded −.01349641 ±2.7e−7), submitted 65,536 sample seed1 status warn, qualified true, R-hat1.0146 warning. 39.41 µHa/e below listed −.013457. Reduced16,384 run failed R-hat (−.01349595±6.2e−7); 4,096 run also failed. No second score in final tiered evidence. Entrant used verifier main83528b6 + PR10 4aaaf93 + PR8 088e4d2; accepted revision retains same capped checkpoint, not earlier [withdrawn invalid uncapped state](https://github.com/quantum-many-body-leaderboard/open-problems/pull/16#issuecomment-7759299138). No deterministic claim. |

Event totals: 3 merged PRs, 10 accepted instance entries, 2 submitted improvements over listed bars (one exact Grok, one mixed MC), 8 first-state baselines (Devin), no double-credit to individual agents for #16. Not an all-account acceptance total; not added to the Dec24 experiment or submission census. No live scoreboard refresh verified.
