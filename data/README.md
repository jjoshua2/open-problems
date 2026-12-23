# Data

- `experiments.jsonl`: every experiment, one per line, with its outcome, evidence and source commits. IDs match the tables (F for failed, V for overtaken, E for the rest).
- `backlog.jsonl`: every open item.
- `untried.csv`: every scorable leaderboard row without an entry from this account on 2026-12-23, with the value to beat and its group in UNTRIED.md.
- `branches.csv`: every branch, with its status and whether it was or could be deleted.
- `our-results.csv`: our current state for each open problem, one row each, edited by hand. `status` is `entered`, `not submitted` (we have a state, no entry) or `started` (an open claim, no energy yet). `evidence` is `sampling`, `short run`, `passed` (two full-budget runs of the official verifier by us) or `deterministic`. Energies are in the leaderboard's units: per site, or per electron in Hartree for the electron gas. Impurity energies are totals.
- `progress.csv`: every open problem with its stage, listed energy and ours. Made by `python3 library/progress.py`, don't edit.

Example: `grep -i "backflow" experiments.jsonl | grep '"outcome": "failed"'`
