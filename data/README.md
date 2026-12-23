# Data

- `experiments.jsonl`: every experiment, one per line, with its outcome, evidence and source commits. IDs match the tables (F for failed, V for overtaken, E for the rest).
- `backlog.jsonl`: every open item.
- `untried.csv`: every scorable leaderboard row without an entry from this account on 2026-12-23, with the value to beat and its group in UNTRIED.md.
- `branches.csv`: every branch, with its status and whether it was or could be deleted.

Example: `grep -i "backflow" experiments.jsonl | grep '"outcome": "failed"'`
