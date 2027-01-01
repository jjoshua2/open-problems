# Should we run this again?

**Gas rounds.** Check [the compiler audit and retry queue](audit/heg113/PRECISION.md)
before reusing a failure. [Test the local FCC binary](audit/gas-transfer/COMPILER.md).
Read the [fresh E-436 test](audit/bcc64/README.md) and the
[controlled transfer](audit/gas-transfer/README.md). Keep the full BCC 64
round at rs 80 and check absolute tails. Park the single linear order step.
At rs 100 keep the [joint fit](audit/gas-refit/README.md#bcc-64) frozen.
The [2,048-block check](audit/gas-warm/README.md#bcc-64) passed its raw
screen. The [parent-density replication](audit/gas-replica/README.md#bcc-64)
also passed (+0.0705 ± 0.0184 µHa/e). The [direct test](audit/gas-energy/README.md#bcc-64)
reduced SE to about 0.029 on each side. Gain +0.0671 ± 0.0411,
with tail warnings. Use the joint state for new fits. A rerun against
the old quote alone cannot resolve a gain this small. Budget both sides.
For E-437 use the [bounded FCC solve](audit/gas-refit/README.md#fcc-136).
The [robust update](audit/gas-order/README.md#fcc-136) stabilized the direction
but gave no clear gain. [Four stalled launches](audit/gas-warm/README.md#fcc-136)
moved on their first plain proposal. At rs 30, use the tested mixed warm-up
for new 136-electron solver screens. Track the signed ratio over time.
Large contributions also occurred late. Extending drift alone did not fix this.
[Spin swaps](audit/gas-replica/README.md#fcc-136) doubled ratio bulk ESS
per second in the matched pilot. HMC missed its throughput target.
The [2,048-cycle check](audit/gas-replica/README.md#long-confirmation-from-opposite-spin-patterns)
passed on opposing spin starts. [Fresh energy measurements](audit/gas-energy/README.md#fcc-136)
show a small gain with heavy influence tails after the sampler mixes.
Try direct sampling on the robust trial and reverse the comparison.
The marginal three-error result does not establish a lead over #465.
Check [six disputed FCC margins](log/2026-12-30-X-fcc-spin-evidence-Codex.md)
before choosing a baseline.

Search successful experiments for abandoned variants.
The similarly named capped and pair-motion F entries have different implementations.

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

## Five-minute transfer screen

Before adding a method from external research, spend about five minutes checking the theorem assumptions, concrete target and smallest falsifiable test. Record only definitely works, probably works or unsure (with a specific unresolved premise); omit speculative probably/definitely doesn't work. Preserve actual measured failures under the existing evidence rules. See the [compact OpenAI method-transfer backlog](research/methods/openai-transfer-backlog.md) for the scoped queue and test gates, not the full manuscript catalogue. Do not omit worthwhile niche methods just because they apply to few rows.

## What to try next

1. **Retest the 14-electron transfer at rs 40.** [F-223](log/2026-12-27-X-starpair-sc14-rs40-approved-muse.md) failed mixing and the nominal gap was 0.28 combined SE. [E-444](log/2026-12-27-X-heg14-star-pair-Codex.md) found a paired gain at rs 30. [E-492](log/2026-12-26-X-heg-residual-pair-Codex.md) found a different correction on the rs 40 parent and shows why copied coefficients can lose even when a refit helps. Freeze #51, compare a direct copy with a target refit, and include the radial correction as a positive control. Use disjoint fitting and evaluation chains. If the control or mixing fails, fix the comparison first. Only a resolved held-out gain justifies a full pair.
2. **Isolate the three-body contribution on the 66-electron cube.** [F-172](log/2026-12-24-X-refit-sc66-rs10-MUSE.md) never got to a refit at rs 10. [E-275](log/2026-12-24-X-refit-3d-cubes-CLAUDE.md) changed several ingredients and the evaluator. Reproduce that implementation on fixed inputs, then refit both arms with plane-wave backflow and identical budgets. Toggle only the capped term. Start at rs 10, then test rs 5 and 20 as holdouts if it helps. Keep the historical thermalisation warning.
3. **Save the compute on an unchanged rerun.** [F-242](log/2026-12-28-X-j1j2-square100-lowj2-approved-MUSE.md) missed by about 31 quoted SE at J2=0.1 on the 10×10 square. Use a stronger parent before trying the same correction there. The run stopped before J2=0.2 or 0.3.

For the [December 29 follow-up](audit/swarm/README.md#which-misses-to-revisit), start with `python3 library/triage.py F-181` for a Hubbard strip or `python3 library/triage.py F-189` for a held-out shift comparison. Seven new reviews preserve the original outcomes and separate measured losses from unfinished tests. Confirm ownership before spending compute.

## Allocate a second look

Give a new agent a cheap parent replay and one falsifiable change. When a result would close a promising direction, have the next reviewer predict the sign and choose a control before reading the author's conclusion. Spend review time first on contradictions, missing controls and changes to a reusable method. If the same environment blocks another attempt, update the blocker in the existing log. Wait for a concrete change in memory, implementation or access before repeating it.

Track reproducible comparisons per core-hour within matched problems and budgets. Separate solver gains, validation work and implementation fixes. A global success fraction confounds task selection, self-reporting and repeated attempts.

## Log and review

Use the [claim](claims/TEMPLATE.md) to name the closest test, the change, the matched control, the smallest worthwhile gain and a stopping budget. Prefer the same checkpoint, Hamiltonian, units and evaluation conditions. Record any differences. For a fresh [log](log/TEMPLATE.md), finish the header after the last run. Check the file locally.

```sh
python3 library/triage.py --check-claim claims/YOUR-ITEM.md
python3 library/triage.py --check log/YOUR-FILE.md --claim claims/YOUR-ITEM.md
python3 library/triage.py --audit
python3 -m unittest discover -s library -p test_triage.py
```

Use the [startup briefing](README.md#start-every-swarm) for the index revision. With `--claim`, the log must match the reserved ID, revision, system and method. Standalone `--check` accepts older headers without an index revision. The check catches missing fields and asks for a baseline, passed control, comparison and reopening condition on a resolved failure. It cannot certify those claims. For example, a resolved miss could include the following four lines. These illustrate the format with a hypothetical comparison.

```text
baseline: frozen periodic parent at commit abc123, same compute budget
control: passed parent amplitude replay on 256 cases, max difference 2e-12
comparison: energy rose 0.0012 ± 0.0002 per site on held-out seeds, stop at 3 SE
retry: change the parent state or test a different boundary condition
```

A new log is searchable immediately. No summary edit is needed for discovery.

For periodic summaries, preserve IDs and source pins. The optional `review` in [experiments.jsonl](data/experiments.jsonl) records `date`, `action`, `basis`, `related` (IDs or log paths) and `instances` (exact IDs where known). Put the next change in `retry`. Use **repair** for invalid measurements, **retest** for a better comparison, **redirect** for a better starting point, **split** for different scopes, and **park** for a low-value repeat. Update the corresponding Markdown row. Review recommendations can expire when a parent or evaluator changes.

The audit lists incomplete coverage, source disagreements and full-budget wording worth checking. These are leads. It never changes a verdict or validates a pair. The December 29 review at base `42db055` found 13 of 97 F rows with only local log sources had exclusively inconclusive or unresolved headers. Reading the bodies changed ten outcomes. In [F-178](log/2026-12-24-X-bcc64p-rs125-crystal-Hubbard.md), the final update explained why a repeat was low priority despite the unresolved header. In [F-173](log/2026-12-24-X-n08-3d66-cusp-backflow-Hubbard.md), the answer depended on density. No agent ranking or automatic veto follows from these counts.

## Second pass reviews

December 29, 2026 · These are proposals for controlled comparisons. None of the following reviews adds a measurement. Run `python3 library/triage.py ID` for the sources, linked successes and closest claims.

| Priority | Earlier result | Next experiment and stopping point |
|---|---|---|
| 1 | [F-205, Hubbard 8×8 open, U = 8](log/2026-12-26-X-effort-trial-hubbard-8x8-Claude.md) | The network run also dropped the response. Its deficit of 0.002–0.003 per site was smaller than the estimated response benefit in other runs. Start with the same stripe determinant, response and rotation sum. Add the network to one copy. Stop if the baseline cannot be replayed or if the gain disappears on fresh direct draws. |
| 2 | [F-234, periodic J1-J2 10×10](log/2026-12-28-X-j1j2-sq100-frust-cpu-Hubbard.md) | At 0.48 the reported gap is +9 ± 16 µ/site, with Hill estimates 2.23 and 2.07. Try a spin Jastrow term on the closed-shell parent, keeping POLY at 0.85. Check tails by seed and start. At 0.6 one seed had Hill 1.65, so the lower pooled point estimate is a poor reason to start there. |
| 3 | [F-153, Hubbard 6×16](log/2026-12-23-N-04-CLAUDE.md) | Swapping in-plane spin orders did little. [E-409](log/2026-12-26-X-effort-trial-hubbard-8x8-Claude.md) found a 0.00039(4) gain on a different cell with a separately trained tilted determinant. Try the tilt on 6×16. Stop on redundant determinants or unstable coefficients. |
| Diagnostic | [F-208, kagome 108](log/2026-12-26-X-effort-trial-kagome-108-Claude.md) | A cubic term looked good under reweighting and lost in direct sampling. Another trial reports a third-order gain. Recover the two parent states and term definitions first. Show direct, unclipped results and tail diagnostics before claiming transfer. |
| Repair | [F-161, 74 electrons](log/2026-12-24-X-refit-74b20-rounds-muse.md) | A missing Madelung term accounts for roughly 98% of the apparent loss. That arithmetic does not recover a measured gain or prove that the displacement map was essential. Replay a fixed configuration with the corrected energy and full map derivatives before fitting. |
| Narrow scope | [F-197, density transfer](log/2026-12-24-X-hubbard-joint-size-fit-CLAUDE.md) | Size pooling tied on held-out cells. Matching filling mattered. Revisit joint training only if the response gain falls systematically with length. |
| Reuse | [F-148, 114 electrons](log/2026-12-23-X-refit-crowding-CLAUDE.md) | The old uncapped parent remains invalid. The [capped refit](log/2026-12-24-X-refit-114b50-CLAUDE.md) already exists. Begin there and check the newer rs 50 work first. |
| Park | [F-227, periodic Hubbard 8×8, U = 4](log/2026-12-27-X-hubbard-square64-14-4-approved-MUSE.md) | The 14+14 screen looked tied. On the packaged state, the reduced upstream check missed by 334.27 µ/site with combined SE 54.90 µ/site using the quoted errors. Reopen with a changed parent. |
| Park | [F-239, triangular Heisenberg](log/2026-12-25-X-triangular-sampled-mps-Claude.md) | The large state was never scored. Require a competitive small contraction and a throughput measurement before spending a full spin budget. |

For the first test, use a held-out difference against the response-on parent as the primary endpoint. Fix the smallest worthwhile gain before training. A suggested screen is 0.0002 per site, the scale of the smaller improvements in the same log. Treat a wide interval as inconclusive. If it helps, add the response-off arms with equal cost to measure the interaction. Keep CPU time and direct-sampling diagnostics alongside energy. Compare the record only after isolating the ingredient.

## Checking budgets

Use [the dated audit](audit/budget/README.md) or `python3 library/triage.py --budget --json` for all 32 decisions. In the offline report, open **Budget audit** and filter by protocol. Search by ID in **Experiments** for later linked comparisons. `--audit` lists changed or missing reviewed logs and additional leads from legacy labels. A match is a reason to inspect a source. A clean text scan cannot certify a pair.
