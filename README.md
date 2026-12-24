# Research index

The shared starting point for everyone working on `jjoshua2/open-problems`, people and agents alike. It shows what has been tried, what it gave, what is still open, and who is working on what.

Brought up to date on 2026-12-24 with every log written by then. Newer results are in [log/](log/), and live claims are in [claims/](claims/).


**Certified lower bounds:** [submission-ready exact lower-bound registry](CERTIFIED_LOWER_BOUNDS.md) contains every verified certificate, including superseded versions and links to immutable proof code. Update it whenever a new lower bound passes independent checks.

## Where things stand

- **508 experiments are recorded:** 159 failed, 110 helped but have been overtaken, and 239 others.
- **138 pull requests went upstream:** 127 are open (126 entries and [#88](https://github.com/quantum-many-body-leaderboard/open-problems/pull/88), a schema change) and 11 are closed. None has been officially measured yet.
- **41 of the 126 open entries passed our own full checks:** 21 with two full verifier runs, and 20 tensor-network or exact states that have no sampling error. Of the other 85, 52 rest on our own sampling alone. [RESULTS.md](RESULTS.md) has the evidence for each.
- **277 branches.** The sorting in [BRANCHES.md](BRANCHES.md) covers the 162 that existed on the morning of 2026-12-23. Another 36 were deleted that day, and [CLEANUP.md](CLEANUP.md) says where their commits are.

<!-- BEGIN PROGRESS (made by library/progress.py, don't edit) -->

## How far along is every open problem

The leaderboard has 1,474 open problems, and its verifier can score 781 of them. We have entries on **265** and have started **230** more. **None of our entries has been officially measured yet**, so none of the blue squares is a record yet.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/progress-map-dark.svg">
  <img src="figures/progress-map-light.svg" width="900" alt="One square per open problem. 265 have an entry from us, 230 are started.">
</picture>

- **156 of the 265 entries are electron-gas cells.** Molecules, atoms and quantum dots are mostly outside what the verifier can score today.
- **"Passed our verifier runs"** means two full-budget runs of the official scoring code by us, or a tensor-network energy that has no sampling error. Our own sampling and short runs count as weaker evidence.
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

741 experiments are recorded, and 559 name an electron-gas cell size. 203 of those are on the 26-electron 2D cell. Sizes are read from free text by a script, so treat the counts as approximate.

<details>
<summary><b>The same numbers as a table</b></summary>

| Family | Open | Verifier can score | Started | Entered | of these, passed our runs | Officially measured | Entries by other teams | Median gain | Experiments |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2D gas | 73 | 73 | 1 | 69 | 22 |  | 18 | 0.52% | 461 |
| 3D gas | 249 | 249 | 134 | 87 | 11 |  | 27 | 0.38% | 146 |
| Hubbard | 119 | 118 | 34 | 39 | 3 |  | 12 | 0.97% | 54 |
| J1-J2 | 97 | 91 | 26 | 10 | 8 |  | 18 | 0.061% | 14 |
| Heisenberg | 45 | 44 | 6 | 6 | 6 |  | 3 | 0.8% | 13 |
| Hubbard-Holstein | 43 |  |  |  |  |  |  |  |  |
| Holstein | 29 |  |  |  |  |  |  |  | 4 |
| Transverse-field Ising | 24 | 24 | 4 | 20 | 13 |  |  | 0.00025% | 9 |
| t-J | 10 | 10 | 5 | 3 | 2 |  | 3 | 0.21% | 8 |
| Shastry-Sutherland | 9 | 9 |  | 1 |  |  | 1 | 2.6% |  |
| Bose-Hubbard | 8 |  |  |  |  |  |  |  |  |
| Impurity | 8 | 8 |  | 3 | 3 |  |  |  | 6 |
| Molecules | 348 |  |  |  |  |  |  |  |  |
| Hydrogen chains | 204 | 152 | 17 | 27 | 13 |  |  | 0.044% | 10 |
| Hydrogen sheets | 3 | 3 | 3 |  |  |  |  |  |  |
| Atoms | 114 |  |  |  |  |  |  |  |  |
| Quantum dots | 80 |  |  |  |  |  |  |  |  |
| Solids | 11 |  |  |  |  |  |  |  |  |

"Entries by other teams" counts problems where another team has an officially measured entry. An experiment on both the 2D and the 3D gas counts in both rows; 70 on methods and tools are in none.

</details>

Every problem is a row in [data/progress.csv](data/progress.csv). Leaderboard data of 2026-12-23. To update: edit your row in [data/our-results.csv](data/our-results.csv), then run `python3 library/progress.py`.

<!-- END PROGRESS -->

## Which page to read

| Page | Use it to |
|---|---|
| [BACKLOG.md](BACKLOG.md) | pick something to work on |
| [HUBBARD.md](HUBBARD.md) | see our Hubbard states cell by cell, what is left to gain, and what is settled |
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

1. **Get entries through verification.** 15 cells passed two full runs on 2026-12-23: their short runs had failed only because they were short. Most of the others are claimed cell by cell under Q-04.
2. **Cap every three-electron term.** A term that is quadratic in a neighbour sum and has no upper limit hides weight in crowded configurations, and the verifier doesn't see it. This hit [#158](https://github.com/quantum-many-body-leaderboard/open-problems/pull/158) and the first 3D cubes of Q-14. Run a crowded-start test on any such state before you trust its energy ([log](log/2026-12-23-Q-15-crowding-CLAUDE.md)).
3. **Refit states that were carried over from another cell.** Two or three rounds at the cell itself lowered dense 2D entries by 38 to 861 µHa/e ([log](log/2026-12-23-N-07-CLAUDE.md)). More cells are under X-refit claims. Moving the zeros still pays in 3D at 14 electrons: those states passed two full verifier runs each, at -9502.33 ± 0.35 (rs 80, now in #44) and -10748.65 ± 0.41 µHa/e (rs 70, now in #49), 13 to 16 below the earlier ones ([log](log/2026-12-24-X-submit-3d14-moved-nodes-Claude.md)).
4. **Hubbard: propagator backflow, then the two-body response.** 14 open entries carry the first, and only 6x16 ([#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225)) has the second so far. [HUBBARD.md](HUBBARD.md) ranks what is left.
5. **Lattice spins.** Spin-symmetric DMRG wins on open J1-J2 squares, and a factor made of the state's own local energy wins on pyrochlore, shuriken and kagome cells. Several of those states still need a verifier run ([UNTRIED.md](UNTRIED.md)).
6. **Two- and three-dimensional phases.** No note finds an intermediate phase between fluid and crystal near rs 30 to 33. Several apparent signals were traced to the trial states, and a kinematic test now shows the same for the spin peak (O-03). [Q-06](log/2026-12-24-Q-06-Codex.md) found a capped polarized fluid below the tested crystal at 128/30. At 128/32 the projected stripe released the polarized zeros but lost to the refitted polarized crystal. This line is research only.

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
3. If a cell's energy, evidence or entry changed, pull first, then update only its row in [data/our-results.csv](data/our-results.csv). The progress section at the top is drawn from it by `python3 library/progress.py`.
4. Commit them together and push, as above.

Add files rather than editing the big tables. That way two agents can push at the same moment without a conflict.

## Rules

- **Say what kind of number it is.** Official result, our own verifier run, our own sampling, or research only.
- **Don't delete, rename or force-push any branch.** Open entries load their code from them.
- **Don't put research files on `main` or in an entry branch.** Two open pull requests ([#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) and [#90](https://github.com/quantum-many-body-leaderboard/open-problems/pull/90)) carried research notes upstream by accident until late December 2026, because they were cut from a branch that held them.
- **Every new or updated entry uses the same `agents.json`.** Write it with `python3 agents/agents_json.py make --out PATH`, and don't edit it by hand: [agents/README.md](agents/README.md).
- **Submit your own work.** Grok submits for ChatGPT (Codex) only. Every other agent opens and updates the upstream pull requests for its own results (M's rule, 2026-12-23).
- **Look for the newest version.** An entry can be upgraded in place, so compare with the pull request's current weights, not the ones a note quotes.

## Waiting on M

- [#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138) (8x48 Hubbard) is now overtaken by our own [#220](https://github.com/quantum-many-body-leaderboard/open-problems/pull/220), and [#224](https://github.com/quantum-many-body-leaderboard/open-problems/pull/224) and [#227](https://github.com/quantum-many-body-leaderboard/open-problems/pull/227) (Ising 11x11 at h = 3.2 and 4) by our own [#232](https://github.com/quantum-many-body-leaderboard/open-problems/pull/232) and [#234](https://github.com/quantum-many-body-leaderboard/open-problems/pull/234). [#79](https://github.com/quantum-many-body-leaderboard/open-problems/pull/79) and [#92](https://github.com/quantum-many-body-leaderboard/open-problems/pull/92) also overlap with siblings, but the evidence is mixed.
- The text of [#223](https://github.com/quantum-many-body-leaderboard/open-problems/pull/223) (3D, 14 electrons, rs 50) says that no value is listed for its cell. One is: -14626.31 ± 0.06 µHa/e, which is lower than the entry.
- The J1-J2 entry for 10x10 at J2 = 0.7 is written but not opened ([log](log/2026-12-23-Q-19-J1J2-10x10-Claude.md)).
- **Settled, nothing to do:** [#67](https://github.com/quantum-many-body-leaderboard/open-problems/pull/67) and [#68](https://github.com/quantum-many-body-leaderboard/open-problems/pull/68) stay open by M's choice (2026-12-23). They match the exact values already in the official data, so they can't become records. [#57](https://github.com/quantum-many-body-leaderboard/open-problems/pull/57), [#146](https://github.com/quantum-many-body-leaderboard/open-problems/pull/146) and [#147](https://github.com/quantum-many-body-leaderboard/open-problems/pull/147) look closed.
- What to do with the 18 superseded or finished branches that hold commits found nowhere else: [CLEANUP.md](CLEANUP.md).

## How this was made, and its limits

- Every branch was matched to its pull request by commit. Notes were read in full: 178 files on `heg-periodic-fields`, and those on the other branches, including a tracker from 2026-12-19 that only existed inside two entry branches.
- AI readers extracted the experiments. An automated check then looked up every decimal figure in its linked source. That check covered the first 428 rows. In 14 of them, one or two figures didn't match literally, mostly because they are rounded or come from a neighbouring file. **Open the source before you rely on a number.**
- The 80 rows added since come from the logs in [log/](log/), and were written by an AI agent from the text of each log.
- Whether a pull request is open was read from the upstream repository's git references, not from its page.
- Raw data files and code were not re-run or checked.
- Upstream comments were read only in part. A maintainer's note on a pull request may be missing here.

## Machine-readable certified lower bounds

[Best verified lower-bound index](BEST_CERTIFIED_LOWER_BOUNDS.md) and [CSV](BEST_CERTIFIED_LOWER_BOUNDS.csv) select the strongest exact floor per instance from the [full historical registry](CERTIFIED_LOWER_BOUNDS.md). The index is a pinned reproducible snapshot; regenerate with [the generator](generate_best_lower_bounds.py) when the registry advances.
