# Data

- `experiments.jsonl`: every experiment, one per line, with its outcome, evidence and source commits. IDs match the tables (F for failed, V for overtaken, E for the rest).
- `backlog.jsonl`: every backlog item. Where it is not free, `status`, `result`, `still_open` and `logs` say what came of it. `status_date` is the day the status was last checked. The `claims/` folder decides who holds what.
- `untried.csv`: the 684 scorable leaderboard rows that had no entry from this account on the morning of 2026-12-23. `to_beat` is the best variational value, official entries included, and `official_entry_by` names the team if an official entry holds it. `rival_prs` and `best_open_rival` are other teams' open pull requests on 2026-12-24. `our_stage` is `entered`, `state, not entered`, `claimed` or empty, with our energy and pull request. `lane` and `group` are from UNTRIED.md.
- `branches.csv`: every branch, with its status and whether it was or could be deleted.
- `our-results.csv`: our current state for each open problem, one row each, edited by hand. `status` is `entered`, `not submitted` (we have a state, no entry) or `started` (an open claim, no energy yet). `evidence` is `sampling`, `short run`, `passed` (two full-budget runs of the official verifier by us) or `deterministic`. Energies are in the leaderboard's units: per site, or per electron in Hartree for the electron gas. Impurity energies are totals.
- `progress.csv`: every open problem with its stage, listed energy and ours. Made by `python3 library/progress.py`, don't edit.

Example: `grep -i "backflow" experiments.jsonl | grep '"outcome": "failed"'`
