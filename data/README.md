# Data

- `experiments.jsonl`: every experiment, one per line, with its outcome, evidence and source commits. IDs reference the original tables (F for the failure archive, V for overtaken, E for others). Read `outcome` separately. An optional [review](../TRIAGE.md) adds a dated recommendation, supporting evidence, related IDs or log paths and exact instance IDs. A full-budget label alone does not establish a pair.
- `backlog.jsonl`: every backlog item. Where it is not free, `status`, `result`, `still_open` and `logs` say what came of it. `status_date` is the day the status was last checked. The `claims/` folder decides who holds what.
- `untried.csv`: the 684 scorable leaderboard rows that had no entry from this account on the morning of 2026-12-23. `to_beat` is the best variational value, official entries included, and `official_entry_by` names the team if an official entry holds it. `rival_prs` and `best_open_rival` are other teams' open pull requests on 2026-12-24. `our_stage` is `entered`, `state, not entered`, `claimed` or empty, with our energy and pull request. `lane` and `group` are from UNTRIED.md.
- `branches.csv`: every branch, with its status and whether it was or could be deleted.
- `our-results.csv`: our current state for each open problem, one row each, edited by hand. `status` is `entered`, `not submitted` (we have a state, no entry) or `started` (an open claim, no energy yet). `evidence` is `sampling`, `short run`, `passed` (two full-budget runs of the official verifier by us), `accelerated` (a custom evaluator), `warm-up review` (a short or uncertain burn-in) or `deterministic`. Energies are in the leaderboard's units: per site, or per electron in Hartree for the electron gas. Impurity energies are totals.
- `entries.csv`: every open pull request on the leaderboard with its cell and energy, other teams' included. `library/entries.py` fills it from the pull requests. For ours, `checks` says how the live state was checked (codes in `library/results.py`), `full_energy` is what our full runs give for the same state, and `log` and `note` are shown in RESULTS.md. Those last columns are edited by hand.
- `progress.csv`: every open problem with its stage, listed energy and ours. Made by `python3 library/progress.py`, don't edit.

Example: `grep -i "backflow" experiments.jsonl | grep '"outcome": "failed"'`

Run `python library/audit_evidence.py` before reusing a historical measurement. See the [evidence audit](../audit/followup/README.md) for the updated PR list, archived scorecard matches and the scope of the dated entry tables.
