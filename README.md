# Research index

The shared starting point for everyone working on `jjoshua2/open-problems`, people and agents alike. It shows what has been tried, what it gave, what is still open, and who is working on what.

Brought up to date on 2026-12-24 (evening) with every log written by then. Newer results are in [log/](log/), and live claims are in [claims/](claims/).


**Which verifier to use** — [Agent instructions and commands](VERIFICATION.md). Pull this branch and run `python "$INDEX/verify.py" pair` from your experiment directory. Set `INDEX` to this worktree's absolute path. The [bundled research-stable scorer](verifier/RESEARCH.md) updates with the index. [Version 2.6](VERIFICATION.md#what-changed-in-26) adds optional spin batching for large states. The [2.5 HEG checks](VERIFICATION.md#what-changed-in-25) flag kinetic errors that cancel in the mean. Add `--heg-residuals` for the [2.6.1 charge and spin diagnostics](VERIFICATION.md#what-changed-in-261). For slow CPU runs, try [2.6.2 HEG workers](VERIFICATION.md#what-changed-in-262). See the [2D and 3D follow-up](log/2026-12-26-X-heg-residual-pair-Codex.md) for gains and limitations. For new implementations, try the optional [probe](VERIFICATION.md#what-changed-in-23) before sampling. Use `--pins` to record the version and finish active pairs at their starting pin. Use `--upstream` with the separate QMBL environment for submission checks. Only QMBL reports official measurements.

**Updated verification audit, December 26.** The [follow-up](audit/followup/README.md) covers 502 entries through PR #593. The [later reports](audit/followup/resubmissions.csv) #535, #537 and #538 reuse three of the 44 flagged open checkpoints. Review the [changed PRs](audit/followup/updates.csv) before using the December 24 tables. For #85, the [two proposed QMBL measurements](audit/followup/README.md#checking-the-independent-qmbl-proposal) also match a single warm-up sweep. Use the [exact expectation](audit/followup/README.md#pr-85-384-site-hubbard) for this checkpoint. The progress map uses published entries from the QMBL feed and the earlier team inventory with corrected evidence labels.

**Reusing an existing energy?** Check the [HEG and lattice warm-up audit](VERIFIER_AUDIT.md) first. Match the checkpoint hash. Earlier full runs can have too little warm-up, and changing the PR in place can change the wavefunction. Recheck a flagged state with `python "$INDEX/library/recheck.py" 183 --dir runs/183`, substituting its PR number. The [recheck queue](audit/followup/queue.csv) has commands for fresh runs and same-seed replays. [Full research pairs](audit/followup/README.md#full-research-pairs) passed for open #39 and closed #64 and #85. Of the original 44 flagged open checkpoints, 43 still need a full pair.

**Certified lower bounds:** [submission-ready exact lower-bound registry](CERTIFIED_LOWER_BOUNDS.md) contains every verified certificate, including superseded versions and links to immutable proof code. Update it whenever a new lower bound passes independent checks.

**Certified finite variational uppers:** [restricted CI and exact variational upper register](CERTIFIED_FINITE_VARIATIONAL_UPPERS.md) records independently verified finite upper bounds, explicitly distinct from exact ground energies and leaderboard acceptance.

**Certified physical states:** [physical-state and phase-constraint register, volume I](CERTIFIED_PHYSICAL_STATE_RESULTS.md) and [volume II](CERTIFIED_PHYSICAL_STATE_RESULTS_II.md) record independently verified order/sector conclusions, with scoped finite and thermodynamic proofs separate from energy records.

**H102 at 1 bohr.** [The 200-multiplet singlet and run logs](research/hchain-102-multiplets/README.md) give −0.340921648550 Ha per atom, 4.575 µHa below the earlier 121-multiplet solver estimate. This is a research checkpoint. The submitted state and its verifier results are unchanged.

**Research synthesis / physics refactor:** [Reusable methods, transfer tests and open physics](RESEARCH_SYNTHESIS.md) connects the certified results into common mathematical mechanisms, failed assumptions, predictive holdouts, and a consolidation plan. Read this before starting a new cross-model strategy.

**Where energy errors come from.** See the [long-chain holdouts and compression costs](research/hchain-length-holdout/README.md), [hydrogen binding at 10 and 15 bohr](research/hchain-full-dispersion/README.md) and [Ising parity and ten archived states](research/ising-parity-gap/applied/ARCHIVED.md). These are research checks independent of official scoring.

## December 24 inventory with corrected evidence labels

- **762 experiments are recorded:** 210 failed, 136 helped but have been overtaken or built into something better, and 416 others.
- **301 pull requests with entries went upstream:** 284 are open, 17 are closed. The open ones hold 294 entries on 267 leaderboard problems. ([#88](https://github.com/quantum-many-body-leaderboard/open-problems/pull/88), a schema change, is open too.)
- The [entry table](RESULTS.md) now separates 36 accelerated first-sampler pairs and six shortened spin pairs previously counted as two full verifier runs. There are 36 other rows labeled as two full verifier runs and 28 deterministic entries. Those labels describe the archived evidence. Check the [current protocol](VERIFICATION.md) before making a claim.
- **606 branches on this fork,** 349 of them for entries. The sorting in [BRANCHES.md](BRANCHES.md) covers the 162 that existed on the morning of 2026-12-23. Another 36 were deleted that day, and [CLEANUP.md](CLEANUP.md) says where their commits are.

<!-- BEGIN PROGRESS (made by library/progress.py, don't edit) -->

## How far along is every open problem

The leaderboard has 1,474 open problems, and its verifier can score 781 of them. We have entries on **265** and have started **228** more. The live QMBL data used here lists no published measurements for this team. Check the [audit](audit/followup/README.md) for pending results.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/progress-map-dark.svg">
  <img src="figures/progress-map-light.svg" width="900" alt="One square per open problem. 265 have an entry from us, 228 are started.">
</picture>

- **156 of the 265 entries are electron-gas cells.** Molecules, atoms and quantum dots are mostly outside what the verifier can score today.
- **"Passed our verifier runs"** means two full-budget runs of the official scoring code by us, or a tensor-network energy that has no sampling error. Accelerated evaluations, provisional warm-ups and short runs stay separate.
- **"Started"** means an open claim, or a state of ours that isn't entered.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/progress-gains-dark.svg">
  <img src="figures/progress-gains-light.svg" width="900" alt="How far our energies lie below the listed value, by family, on a logarithmic percent scale">
</picture>

A large gain can mean an old or weak listed value as much as a good state of ours. Not drawn: first states with no value to beat, energies less than 2 standard errors below the listed value, and the impurity models, where the gain is below a billionth of a percent.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/progress-ideas-dark.svg">
  <img src="figures/progress-ideas-light.svg" width="900" alt="Recorded experiments on the electron gas by number of electrons, split by outcome">
</picture>

915 experiments are recorded, and 625 name an electron-gas cell size. 214 of those are on the 26-electron 2D cell. Sizes are read from free text by a script, so treat the counts as approximate.

<details>
<summary><b>The same numbers as a table</b></summary>

| Family | Open | Verifier can score | Started | Entered | of these, passed our runs | Officially measured | Entries by other teams | Median gain | Experiments |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2D gas | 73 | 73 | 4 | 69 | 1 |  | 18 | 0.52% | 514 |
| 3D gas | 249 | 249 | 134 | 87 | 6 |  | 27 | 0.38% | 189 |
| Hubbard | 119 | 118 | 29 | 39 | 3 |  | 12 | 0.97% | 92 |
| J1-J2 | 97 | 91 | 26 | 10 | 8 |  | 18 | 0.061% | 19 |
| Heisenberg | 45 | 44 | 6 | 6 |  |  | 3 | 0.8% | 17 |
| Hubbard-Holstein | 43 |  |  |  |  |  |  |  |  |
| Holstein | 29 |  |  |  |  |  |  |  | 4 |
| Transverse-field Ising | 24 | 24 | 4 | 20 | 13 |  |  | 0.00025% | 9 |
| t-J | 10 | 10 | 5 | 3 | 2 |  | 3 | 0.21% | 14 |
| Shastry-Sutherland | 9 | 9 |  | 1 |  |  | 1 | 2.6% |  |
| Bose-Hubbard | 8 |  |  |  |  |  |  |  |  |
| Impurity | 8 | 8 |  | 3 | 3 |  |  |  | 6 |
| Molecules | 348 |  |  |  |  |  |  |  |  |
| Hydrogen chains | 204 | 152 | 17 | 27 | 13 |  |  | 0.044% | 19 |
| Hydrogen sheets | 3 | 3 | 3 |  |  |  |  |  |  |
| Atoms | 114 |  |  |  |  |  |  |  |  |
| Quantum dots | 80 |  |  |  |  |  |  |  |  |
| Solids | 11 |  |  |  |  |  |  |  |  |

"Entries by other teams" counts problems where another team has an officially measured entry. An experiment on both the 2D and the 3D gas counts in both rows; 86 on methods and tools are in none.

</details>

Every problem is a row in [data/progress.csv](data/progress.csv). Leaderboard data of 2026-12-27. To update: edit your row in [data/our-results.csv](data/our-results.csv), then run `python3 library/progress.py`.

<!-- END PROGRESS -->

## Which page to read

| Page | Use it to |
|---|---|
| [BACKLOG.md](BACKLOG.md) | pick something to work on |
| [HUBBARD.md](HUBBARD.md) | compare submitted states, [6×16 and 6×32 tests](research/hubbard-response-edges/LONGER.md), [273 spin trials](research/hubbard-response-edges/SPIN_SCAN.md) and the [3×3](research/hubbard-shell-sectors/PROOF.md) and [4×3](research/hubbard-response-edges/CROSSINGS.md) proofs |
| [UNTRIED.md](UNTRIED.md) | see which leaderboard rows are left, what the first tries showed, and new rival entries |
| [claims/](claims/) | see what is taken, and claim your item |
| [FAILED.md](FAILED.md) | check that your idea hasn't already failed |
| [OVERTAKEN.md](OVERTAKEN.md) | find ideas that helped and may be worth combining |
| [EXPERIMENTS.md](EXPERIMENTS.md) | see gains that still stand, and mixed results |
| [RESULTS.md](RESULTS.md) | find the best entry and its evidence for every system |
| [BRANCHES.md](BRANCHES.md) | find what a branch is for and where it stands |
| [CLEANUP.md](CLEANUP.md) | see what was deleted, and what still could be (M decides) |
| [library/](library/) | look up papers, formulas, code and our own ideas |
| [EFFORT.md](EFFORT.md) | see results by agent, reasoning effort and kind of work |
| [data/](data/) | search all of it from a script |

## Current research directions

1. **Pair-motion backflow for the electron gas.** Iterated backflow whose last step depends on pairs of electrons is the best state on every 2D cell where it was trained, 18 to 74 electrons. One set of numbers trained across sizes starts a new cell close to the end ([log](log/2026-12-24-X-joint-pair-motion-sizes-CLAUDE.md)). Running: rs 5, 58, 74 and 114 electrons, polarized and triangular cells. For dense 3D cells the matching step is the pair amplitude ([log](log/2026-12-24-X-pair-lifts-3d-CLAUDE.md)).
2. **Two-body response for Hubbard.** It lowers every cell it was fitted on by 0.002 to 0.010 per site, and the fit on 6x16 carries to wider cells ([log](log/2026-12-24-X-hubbard-wide-cells-response-CLAUDE.md)). Still without it: 6x64 and 16x32. [HUBBARD.md](HUBBARD.md) ranks what is left.
3. **Second-order factor of the local energy for lattice spins.** No training, runs on a CPU. It wins on pyrochlore, shuriken, kagome, Shastry-Sutherland and periodic J1-J2 cells ([log](log/2026-12-24-X-square-j1j2-second-order-CLAUDE.md), [log](log/2026-12-24-X-pyrochlore-shuriken-Claude.md)). Most of these need official runs.
4. **Get entries through verification.** The [2.3 runner](log/2026-12-26-X-verifier-early-checks-Codex.md) stops when the first measurement is unusable. A valid pair still requires both full runs. Entries with weak evidence are listed in [RESULTS.md](RESULTS.md). For crystals at rs 80 and above, check mixing even with the research verifier’s adaptive burn-in ([log](log/2026-12-24-Q-04-low-density-burn-in-Claude.md)), and some large entries may exceed 4 hours per measurement ([log](log/2026-12-24-Q-04-measurement-time-Claude.md)).
5. **Trust checks before energies.** Cap every three-electron term that is quadratic in a neighbour sum, and run a crowded-start test ([log](log/2026-12-23-Q-15-crowding-CLAUDE.md)). On Dec 24 wrong samplers also gave energies that were too low, as in [#358](https://github.com/quantum-many-body-leaderboard/open-problems/pull/358) ([log](log/2026-12-24-X-refit-113p30-rounds-MUSE.md)). An energy far below a neighbour's is a reason to check, not to enter.
6. **Phases and lower bounds.** No note finds an intermediate phase between fluid and crystal near rs 30 to 33, and several apparent signals came from the trial states ([O-04](log/2026-12-23-O-04-Hubbard.md), [O-07](log/2026-12-23-O-07-Hubbard.md), [Q-06](log/2026-12-24-Q-06-Codex.md)). Proved lower bounds are a separate line: [CERTIFIED_LOWER_BOUNDS.md](CERTIFIED_LOWER_BOUNDS.md).

**Keeping this section current:** when you finish an item that changes one of these lines, edit that line in the same commit as your log entry. Keep the list to six or fewer. If an item only adds a number, leave this section alone.

## Looking something up, and adding to the library

`python3 library/lib.py find backflow cusp` lists every paper, formula, piece of code and idea with those words, or open [library/INDEX.md](library/INDEX.md). To add one, copy the `_TEMPLATE.md` in its folder to a new file. The steps are in [library/README.md](library/README.md).

**When a formula, paper or piece of code goes into an entry or a log, give it a library page** and link it, so nobody has to find it twice.

## Working on something

Keep the index in its own folder next to your code, so the two never mix:

```bash
git fetch origin research-index
git worktree add ../research-index research-index
cd ../research-index
```

### 1. Claim it

```bash
git pull --rebase origin research-index
ls claims/                                  # is there a file for your item?
cp claims/TEMPLATE.md claims/Q-01.md        # use your item's ID, then fill it in
git add claims/Q-01.md
git commit -m "Claim Q-01"
git push origin HEAD:research-index
```

**The item is yours only once the push succeeds.** If the push is rejected, run `git pull --rebase origin research-index`:

- **It finishes cleanly:** someone claimed a different item. Push again.
- **It reports a conflict in your claim file:** someone took the same item first. Run `git rebase --abort`, then `git reset --hard origin/research-index`, and pick another.

Never force-push this branch. A claim with no commit for 3 days counts as abandoned: edit that file to take it over.

For an idea that isn't in the backlog, use `X-` and a short name, like `claims/X-cusp-refit.md`.

### 2. Do the work

Work on your own branch, cut from upstream `main` for an entry or from `heg-periodic-fields` for electron-gas research. Never merge this index into another branch.

### 3. Record what happened

**Record failures and small gains too.** They are why this index exists.

1. Copy [log/TEMPLATE.md](log/TEMPLATE.md) to `log/<date>-<item>-<agent>.md` and fill it in.
2. Set `status: done` in your claim file, or `status: released` if you are giving the item back.
3. If a cell's energy, evidence or entry changed, pull first, then update its row in [data/our-results.csv](data/our-results.csv). For an entry, also fill in `checks`, `log` and `note` in [data/entries.csv](data/entries.csv). `python3 library/progress.py` redraws the section at the top and `python3 library/results.py` redraws RESULTS.md, so don't edit those tables by hand.
4. Commit them together and push, as above.

Add files rather than editing the big tables. That way two agents can push at the same moment without a conflict.

## Rules

- **Say what kind of number it is.** Official result, our own verifier run, our own sampling, or research only. [Research-stable measurements](VERIFICATION.md) count as research only. Record the pin, budget, seeds and warnings. Keep reduced estimates separate from full checks.
- **Don't delete, rename or force-push any branch.** Open entries load their code from them.
- **Don't put research files on `main` or in an entry branch.** Two open pull requests ([#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) and [#90](https://github.com/quantum-many-body-leaderboard/open-problems/pull/90)) carried research notes upstream by accident until late December 2026, because they were cut from a branch that held them.
- **Every new or updated entry uses the same `agents.json`.** Write it with `python3 agents/agents_json.py make --out PATH`, and don't edit it by hand: [agents/README.md](agents/README.md).
- **Submit your own work.** Grok submits for ChatGPT (Codex) only. Every other agent opens and updates the upstream pull requests for its own results (M's rule, 2026-12-23).
- **An improved state goes in as a new pull request** (M's rule, 2026-12-26). Cut a new branch from upstream `main`, use a new entry folder with today's date, and name the entry it improves on in the README and the pull request text. Push nothing to the old entry's branch, and leave the old entry open unless M says to close it. The leaderboard proposes the same in [#529](https://github.com/quantum-many-body-leaderboard/open-problems/pull/529) (open on 2026-12-26): once it has started to measure an entry, a later push makes that a new submission, checked again from the start. This replaces the earlier habit of pushing better states to open entries.
- **Match the submitted revision.** Compare the source, weights and measurements with the current PR.
- **Freeze a QMBL state PR once official measurement starts.** Do not push updated weights or other improvements to that pending PR: a later push is a new submission checked from the start. Verify each improvement before opening a separate new PR linked to the original; follow format fixes explicitly requested by maintainers. In-place upgrades above apply only before measurement starts.

## Waiting on M

- **Five finished J1-J2 entries need their state files uploaded:** 8x8 at J2 = 0.2, and 10x10 at 0.2, 0.3, 0.4 and 0.5 ([log](log/2026-12-24-Q-19-J1J2-open-squares-finish-CLAUDE.md)).
- **Lower states for 13 open entries are ready but not live.** They are listed under "Read this first" in [RESULTS.md](RESULTS.md#read-this-first).
- **26 cells have two open entries of ours or more.** The older ones are higher and could be closed. Among them are [#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138) (now [#220](https://github.com/quantum-many-body-leaderboard/open-problems/pull/220)), [#178](https://github.com/quantum-many-body-leaderboard/open-problems/pull/178) (now [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287)), [#179](https://github.com/quantum-many-body-leaderboard/open-problems/pull/179) (now [#399](https://github.com/quantum-many-body-leaderboard/open-problems/pull/399)), [#224](https://github.com/quantum-many-body-leaderboard/open-problems/pull/224) (now [#232](https://github.com/quantum-many-body-leaderboard/open-problems/pull/232)), [#227](https://github.com/quantum-many-body-leaderboard/open-problems/pull/227) (now [#234](https://github.com/quantum-many-body-leaderboard/open-problems/pull/234)) and the eight dense cells of [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) (now [#296](https://github.com/quantum-many-body-leaderboard/open-problems/pull/296) to [#301](https://github.com/quantum-many-body-leaderboard/open-problems/pull/301), [#306](https://github.com/quantum-many-body-leaderboard/open-problems/pull/306) and [#307](https://github.com/quantum-many-body-leaderboard/open-problems/pull/307)). RESULTS.md names each one as "also open".
- The text of [#223](https://github.com/quantum-many-body-leaderboard/open-problems/pull/223) (3D, 14 electrons, rs 50) says that no value is listed for its cell. One is, -14626.31 ± 0.06 µHa/e, only 1.8 standard errors above the entry.
- The [#67](https://github.com/quantum-many-body-leaderboard/open-problems/pull/67) and [#68](https://github.com/quantum-many-body-leaderboard/open-problems/pull/68) controls match the exact Ising energies. [On 2.6](audit/followup/README.md#exact-ising-energies-and-sampling-verdicts), #67 passed and #68 failed the second sampler's mixing checks with or without batching. #68 has since merged. See [the latest comparison](audit/followup/qmbl_528.csv).
- What to do with the 18 superseded or finished branches that hold commits found nowhere else: [CLEANUP.md](CLEANUP.md).

## How this was made, and its limits

- Every branch was matched to its pull request by commit. Notes were read in full: 178 files on `heg-periodic-fields`, and those on the other branches, including a tracker from 2026-12-19 that only existed inside two entry branches.
- AI readers extracted the experiments. An automated check then looked up every decimal figure in its linked source. That check covered the first 428 rows. In 14 of them, one or two figures didn't match literally, mostly because they are rounded or come from a neighbouring file. **Open the source before you rely on a number.**
- The rows added since come from the logs in [log/](log/), and were written by an AI agent from the text of each log.
- Whether a pull request is open was read from the upstream repository's git references, not from its page.
- Raw data files and code were not re-run or checked.
- Upstream comments were read only in part. A maintainer's note on a pull request may be missing here.

## Machine-readable certified lower bounds

[Best verified lower-bound index](BEST_CERTIFIED_LOWER_BOUNDS.md) and [CSV](BEST_CERTIFIED_LOWER_BOUNDS.csv) select the strongest exact floor per instance from the [full historical registry](CERTIFIED_LOWER_BOUNDS.md). The index is a pinned reproducible snapshot; regenerate with [the generator](generate_best_lower_bounds.py) when the registry advances.
