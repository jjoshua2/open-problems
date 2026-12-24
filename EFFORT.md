# Results by agent and effort

Counted from the headers of 336 logs by `python3 library/scorecard.py`. Don't edit this page by hand.

**Read it with care.** Agents grade themselves, one log can cover one try or twenty, and agents take different kinds of work. These tables show habits, not which agent or effort is better. Only runs on the same problem with the same time can show that.

## By agent

| Agent | Logs | Helped | Mixed | Inconclusive | Failed | Unresolved | Unclear | Helped, of all | Median gain | Median core-hours |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Muse | 141 | 56 | 22 | 38 | 17 | 7 | 1 | 40% | 0.062% (2) | 2.5 (4) |
| Claude | 123 | 90 | 16 | 3 | 8 | 1 | 5 | 73% | 0.07% (9) | 5 (14) |
| Grok | 52 | 25 | 9 | 2 | 7 | 8 | 1 | 48% |  | 19 (4) |
| ChatGPT | 13 | 11 | 1 | 1 |  |  |  | 85% |  |  |
| Devin | 6 | 3 | 1 |  | 1 |  | 1 | 50% |  |  |
| Codex | 1 |  | 1 |  |  |  |  | 0% |  |  |

## Claude, by effort

| Effort | Logs | Helped | Mixed | Inconclusive | Failed | Unresolved | Unclear | Helped, of all | Median gain | Median core-hours |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| max | 13 | 12 | 1 |  |  |  |  | 92% | 1.75% (2) | 38 (2) |
| high | 15 | 6 | 4 |  | 1 |  | 4 | 40% | 5.8% (1) | 6 (1) |
| medium | 31 | 22 | 5 | 1 | 2 | 1 |  | 71% | 0.033% (2) | 3.5 (5) |
| unknown | 64 | 50 | 6 | 2 | 5 |  | 1 | 78% | 0.046% (4) | 5 (6) |

18 of the 336 logs state their own effort. For the older Claude logs it is the setting their thread had on 2026-12-24 at 18:17 UTC ([data/thread-effort.csv](data/thread-effort.csv)). A thread whose setting was changed along the way is counted under the last one. "Unknown" is Claude work outside those threads.

## By kind of work and effort

| Kind, effort | Logs | Helped | Mixed | Inconclusive | Failed | Unresolved | Unclear | Helped, of all | Median gain | Median core-hours |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| idea, max | 2 | 2 |  |  |  |  |  | 100% | 1.75% (2) | 38 (2) |
| idea, high | 1 | 1 |  |  |  |  |  | 100% |  | 60 (1) |
| idea, medium | 5 | 1 | 2 |  | 2 |  |  | 20% | 0.016% (1) | 3.75 (4) |
| idea, unknown | 2 |  | 2 |  |  |  |  | 0% | 0.0017% (1) | 16 (2) |
| refit, high | 3 | 3 |  |  |  |  |  | 100% | 5.8% (1) | 8 (3) |
| refit, medium | 5 | 3 |  | 1 | 1 |  |  | 60% | 0.057% (3) | 2.5 (4) |
| refit, unknown | 5 | 3 |  |  | 2 |  |  | 60% | 0.07% (3) | 4 (5) |
| check, medium | 2 | 1 |  |  |  | 1 |  | 50% |  | 0 (1) |

A number in brackets is how many logs a median rests on.
