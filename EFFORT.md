# Results by agent and effort

Counted from the headers of 701 logs by `python3 library/scorecard.py`. Don't edit this page by hand.

**Read it with care.** Agents grade themselves, one log can cover one try or twenty, and agents take different kinds of work. These tables show habits, not which agent or effort is better. Only runs on the same problem with the same time can show that.

## By agent

| Agent | Logs | Helped | Mixed | Inconclusive | Failed | Unresolved | Unclear | Helped, of all | Median gain | Median core-hours |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Muse | 393 | 132 | 23 | 44 | 50 | 143 | 1 | 34% | 0.062% (4) | 0 (53) |
| Claude | 169 | 128 | 17 | 3 | 10 | 1 | 10 | 76% | 0.21% (29) | 14 (43) |
| Grok | 79 | 34 | 9 | 6 | 22 | 6 | 2 | 43% | 0.665% (2) | 1.5 (27) |
| Codex | 34 | 12 | 19 |  | 2 | 1 |  | 35% | 0.057% (1) | 14.2 (8) |
| ChatGPT | 15 | 13 | 1 | 1 |  |  |  | 87% |  |  |
| Devin | 10 | 4 | 3 |  | 1 | 1 | 1 | 40% |  | 8 (2) |
| other | 1 |  | 1 |  |  |  |  | 0% |  |  |

## Claude, by effort

| Effort | Logs | Helped | Mixed | Inconclusive | Failed | Unresolved | Unclear | Helped, of all | Median gain | Median core-hours |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| max | 28 | 27 | 1 |  |  |  |  | 96% | 0.21% (11) | 18 (17) |
| high | 18 | 9 | 4 |  | 1 |  | 4 | 50% | 1.2% (3) | 46 (4) |
| medium | 34 | 24 | 6 | 1 | 2 | 1 |  | 71% | 0.033% (2) | 3.5 (5) |
| unknown | 89 | 68 | 6 | 2 | 7 |  | 6 | 76% | 0.1% (13) | 20 (17) |

148 of the 701 logs state their own effort. For the older Claude logs it is the setting their thread had on 2026-12-24 at 18:17 UTC ([data/thread-effort.csv](data/thread-effort.csv)). A thread whose setting was changed along the way is counted under the last one. "Unknown" is Claude work outside those threads.

## By kind of work and effort

| Kind, effort | Logs | Helped | Mixed | Inconclusive | Failed | Unresolved | Unclear | Helped, of all | Median gain | Median core-hours |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| idea, max | 15 | 14 | 1 |  |  |  |  | 93% | 0.21% (9) | 18 (15) |
| idea, high | 2 | 2 |  |  |  |  |  | 100% | 0.9% (1) | 60 (2) |
| idea, medium | 9 | 2 | 3 |  | 4 |  |  | 22% | 0.016% (1) | 3.25 (6) |
| idea, unknown | 31 | 13 | 12 |  | 4 |  | 2 | 42% | 0.23% (9) | 75 (17) |
| refit, max | 2 | 2 |  |  |  |  |  | 100% | 0.163% (2) | 17 (2) |
| refit, high | 9 | 8 |  |  |  | 1 |  | 89% | 1.16% (4) | 30 (9) |
| refit, medium | 17 | 4 | 1 | 5 | 6 | 1 |  | 24% | 0.062% (4) | 1.5 (15) |
| refit, low | 1 |  |  |  |  | 1 |  | 0% |  | 0.1 (1) |
| refit, unknown | 13 | 5 | 2 |  | 6 |  |  | 38% | 0.046% (4) | 3.5 (12) |
| check, max | 4 | 3 | 1 |  |  |  |  | 75% |  | 3 (1) |
| check, medium | 8 | 4 |  |  | 2 | 2 |  | 50% | 0.004% (1) | 0.4 (5) |
| check, low | 81 | 10 |  |  | 1 | 70 |  | 12% |  | 0 (43) |
| check, unknown | 13 | 5 | 5 | 1 |  | 2 |  | 38% |  | 2 (3) |

A number in brackets is how many logs a median rests on.
