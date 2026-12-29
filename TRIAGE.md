# Should we run this again?

Search the cell, then the method. Look for the closest success as well as the closest failure. Start from the research-index worktree after pulling.

```sh
python3 library/triage.py Hubbard 6x32
python3 library/triage.py stripe shift
python3 library/triage.py F-223
```

The first query checks for overlapping claims. The second can find a transferable method on a different cell. The third follows explicit links one step in both directions. Open the cited source through its **last update**. A header can describe the first attempt. A single log can cover several experiments.

The search reads the checkout without a network request. All terms must occur in a row or one source document. It accepts `6×32` and `6x32`, `J1-J2` and `J1J2`, and `rs 40` and `rs40`. It also checks library pages, backlog items and synthesis headings. Each section shows three hits by default. Use `--limit 10` or `--json` for automation. Search misses and claim matches need a manual check. Entries and old checkpoint warnings are dated snapshots. Check the [audit](VERIFIER_AUDIT.md) and [current protocol](VERIFICATION.md) before relying on an energy.

For a browser view, run `python3 library/triage_report.py ../review.html` in the index. Pick a new output filename each time. The standalone file filters reviewed rows, the complete experiment table, logs outside the table and claims marked open. It embeds log and claim text. Keep it local. GitHub source links require a connection. The command line also searches the bodies of indexed logs and checks archive warnings.

## Decide what the evidence rules out

| What happened | Record | Decision |
|---|---|---|
| No usable measurement, including a crash or missing target | unresolved | Repair the blocker or redirect to an existing result. Retry when something changes. |
| A measured comparison cannot resolve the useful effect, or its error is unreliable | inconclusive | Identify the cheapest test that can resolve it. Keep failed diagnostics visible. |
| Correct control, matched comparison, decisive miss on the declared test | failed | Park that setup. Name what would reopen it. |
| Different cells, mechanisms or objectives disagree | mixed | Split the conclusions. State which cells were never run. |
| An ingredient helps but still misses the record | helped or mixed | Keep the gain against the matched parent separate from the leaderboard gap. |

A missed runtime target can rule out an implementation on that machine. A failed mixing check can rule out using that estimate. Neither decides whether a term improves the state. Before retiring a whole method, look for an exact obstruction within its assumptions or a second controlled test that addresses the main alternative explanation. Count independent data and implementations. Two descriptions of one checkpoint supply one observation.

## What to try next

1. **Retest the 14-electron transfer at rs 40.** [F-223](log/2026-12-27-X-starpair-sc14-rs40-approved-muse.md) failed mixing and the nominal gap was 0.28 combined SE. [E-444](log/2026-12-27-X-heg14-star-pair-Codex.md) found a paired gain at rs 30. [E-492](log/2026-12-26-X-heg-residual-pair-Codex.md) found a different correction on the rs 40 parent and shows why copied coefficients can lose even when a refit helps. Freeze #51, compare a direct copy with a target refit, and include the radial correction as a positive control. Use disjoint fitting and evaluation chains. If the control or mixing fails, fix the comparison first. Only a resolved held-out gain justifies a full pair.
2. **Isolate the three-body contribution on the 66-electron cube.** [F-172](log/2026-12-24-X-refit-sc66-rs10-MUSE.md) never got to a refit at rs 10. [E-275](log/2026-12-24-X-refit-3d-cubes-CLAUDE.md) changed several ingredients and the evaluator. Reproduce that implementation on fixed inputs, then refit both arms with plane-wave backflow and identical budgets. Toggle only the capped term. Start at rs 10, then test rs 5 and 20 as holdouts if it helps. Keep the historical thermalisation warning.
3. **Save the compute on an unchanged rerun.** [F-242](log/2026-12-28-X-j1j2-square100-lowj2-approved-MUSE.md) missed by about 31 quoted SE at J2=0.1 on the 10×10 square. Use a stronger parent before trying the same correction there. The run stopped before J2=0.2 or 0.3.

## Allocate a second look

Give a new agent a cheap parent replay and one falsifiable change. When a result would close a promising direction, have the next reviewer predict the sign and choose a control before reading the author's conclusion. Spend review time first on contradictions, missing controls and changes to a reusable method. If the same environment blocks another attempt, update the blocker in the existing log. Wait for a concrete change in memory, implementation or access before repeating it.

Track reproducible comparisons per core-hour within matched problems and budgets. Separate solver gains, validation work and implementation fixes. A global success fraction confounds task selection, self-reporting and repeated attempts.

## Log and review

Use the [claim](claims/TEMPLATE.md) to name the closest test, the change, the matched control, the smallest worthwhile gain and a stopping budget. Prefer the same checkpoint, Hamiltonian, units and evaluation conditions. Record any differences. For a fresh [log](log/TEMPLATE.md), finish the header after the last run. Check the file locally.

```sh
python3 library/triage.py --check log/YOUR-FILE.md
python3 library/triage.py --audit
python3 -m unittest discover -s library -p test_triage.py
```

The check catches missing fields and asks for a baseline, passed control, comparison and reopening condition on a resolved failure. It cannot certify those claims. For example, a resolved miss could include the following four lines. These illustrate the format with a hypothetical comparison.

```text
baseline: frozen periodic parent at commit abc123, same compute budget
control: passed parent amplitude replay on 256 cases, max difference 2e-12
comparison: energy rose 0.0012 ± 0.0002 per site on held-out seeds, stop at 3 SE
retry: change the parent state or test a different boundary condition
```

A new log is searchable immediately. No summary edit is needed for discovery.

For periodic summaries, preserve IDs and source pins. The optional `review` in [experiments.jsonl](data/experiments.jsonl) records `date`, `action`, `basis`, `related` (IDs or log paths) and `instances` (exact IDs where known). Put the next change in `retry`. Use **repair** for invalid measurements, **retest** for a better comparison, **redirect** for a better starting point, **split** for different scopes, and **park** for a low-value repeat. Update the corresponding Markdown row. Review recommendations can expire when a parent or evaluator changes.

The audit lists incomplete coverage, source disagreements and full-budget wording worth checking. These are leads. It never changes a verdict or validates a pair. The December 29 review at base `42db055` found 13 of 97 F rows with only local log sources had exclusively inconclusive or unresolved headers. Reading the bodies changed ten outcomes. In [F-178](log/2026-12-24-X-bcc64p-rs125-crystal-Hubbard.md), the final update explained why a repeat was low priority despite the unresolved header. In [F-173](log/2026-12-24-X-n08-3d66-cusp-backflow-Hubbard.md), the answer depended on density. No agent ranking or automatic veto follows from these counts.
