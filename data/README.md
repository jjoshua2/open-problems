# Data

- `experiments.jsonl`: every experiment, one per line, with its outcome, evidence and source commits. IDs match the tables (F for failed, V for overtaken, E for the rest).
- `backlog.jsonl`: every open item.
- `branches.csv`: every branch, with its status and whether it was or could be deleted.

Example: `grep -i "backflow" experiments.jsonl | grep '"outcome": "failed"'`
