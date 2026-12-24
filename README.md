# Research index

The shared starting point for everyone working on `jjoshua2/open-problems`, people and agents alike. It shows what has been tried, what it gave, what is still open, and who is working on what.

Snapshot of 2026-12-23. Newer results are in [log/](log/), and live claims are in [claims/](claims/).

## Where things stand

- **428 experiments are recorded:** 145 failed, 107 helped but have been overtaken, and 176 others.
- **102 pull requests went upstream:** 94 are open and 8 were closed for our own better entries. None has been officially measured yet.
- **78 of the 93 open entries lack a passing verifier run.** One short run failed its convergence check, or there was no run at all.
- **162 branches:** 130 active, 2 unclear, 5 completed, 25 superseded. Another 36 were deleted on 2026-12-23, and [CLEANUP.md](CLEANUP.md) says where their commits are.

<!-- BEGIN PROGRESS (made by library/progress.py, don't edit) -->

## How far along is every open problem

The leaderboard has 1,474 open problems, and its verifier can score 781 of them. We have entries on **130** and have started **94** more. **None of our entries has been officially measured yet**, so none of the blue squares is a record yet.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/progress-map-dark.svg">
  <img src="figures/progress-map-light.svg" width="900" alt="One square per open problem. 130 have an entry from us, 94 are started.">
</picture>

- **87 of the 130 entries are electron-gas cells.** Molecules, atoms and quantum dots are mostly outside what the verifier can score today.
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

523 experiments are recorded, and 435 name an electron-gas cell size. 184 of those are on the 26-electron 2D cell. Sizes are read from free text by a script, so treat the counts as approximate.

<details>
<summary><b>The same numbers as a table</b></summary>

| Family | Open | Verifier can score | Started | Entered | of these, passed our runs | Officially measured | Entries by other teams | Median gain | Experiments |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2D gas | 73 | 73 |  | 62 | 19 |  | 18 | 0.33% | 364 |
| 3D gas | 249 | 249 | 18 | 25 | 6 |  | 27 | 0.5% | 100 |
| Hubbard | 119 | 118 | 15 | 14 | 1 |  | 12 | 0.76% | 28 |
| J1-J2 | 97 | 91 | 7 | 2 | 2 |  | 18 | 0.079% | 5 |
| Heisenberg | 45 | 44 | 10 | 1 | 1 |  | 3 | 0.46% | 4 |
| Hubbard-Holstein | 43 |  |  |  |  |  |  |  |  |
| Holstein | 29 |  |  |  |  |  |  |  | 1 |
| Transverse-field Ising | 24 | 24 | 10 | 11 | 11 |  |  | 0.00023% | 5 |
| t-J | 10 | 10 |  | 1 |  |  | 3 | 0.33% | 3 |
| Shastry-Sutherland | 9 | 9 | 1 |  |  |  | 1 |  |  |
| Bose-Hubbard | 8 |  |  |  |  |  |  |  |  |
| Impurity | 8 | 8 |  | 3 | 3 |  |  |  | 5 |
| Molecules | 348 |  |  |  |  |  |  |  |  |
| Hydrogen chains | 204 | 152 | 30 | 11 | 4 |  |  | 0.0021% | 4 |
| Hydrogen sheets | 3 | 3 | 3 |  |  |  |  |  |  |
| Atoms | 114 |  |  |  |  |  |  |  |  |
| Quantum dots | 80 |  |  |  |  |  |  |  |  |
| Solids | 11 |  |  |  |  |  |  |  |  |

"Entries by other teams" counts problems where another team has an officially measured entry. An experiment on both the 2D and the 3D gas counts in both rows; 57 on methods and tools are in none.

</details>

Every problem is a row in [data/progress.csv](data/progress.csv). Leaderboard data of 2026-12-24. To update: edit your row in [data/our-results.csv](data/our-results.csv), then run `python3 library/progress.py`.

<!-- END PROGRESS -->

## Which page to read

| Page | Use it to |
|---|---|
| [BACKLOG.md](BACKLOG.md) | pick something to work on |
| [HUBBARD.md](HUBBARD.md) | see the ranked Hubbard ideas and the papers behind them |
| [UNTRIED.md](UNTRIED.md) | see the leaderboard rows we haven't tried, ranked by likely gain per CPU hour |
| [claims/](claims/) | see what is taken, and claim your item |
| [FAILED.md](FAILED.md) | check that your idea hasn't already failed |
| [OVERTAKEN.md](OVERTAKEN.md) | find ideas that helped and may be worth combining |
| [EXPERIMENTS.md](EXPERIMENTS.md) | see gains that still stand, and mixed results |
| [RESULTS.md](RESULTS.md) | find the best entry and its evidence for every system |
| [BRANCHES.md](BRANCHES.md) | find what a branch is for and where it stands |
| [CLEANUP.md](CLEANUP.md) | see what was deleted, and what still could be (M decides) |
| [library/](library/) | look up papers, formulas, code and our own ideas |
| [data/](data/) | search all of it from a script |

## Current research directions

1. **Get entries through verification.** The largest group of open work is evidence, not new states: Q-04 and Q-09. The rs 10 kinetic mismatch (Q-05) is settled: it was a sampling error.
2. **Submit gains that are already on disk.** The moved-node states for 3D 14 electrons passed two full verifier runs each, at -9502.33 ± 0.35 (rs 80, now in #44) and -10748.65 ± 0.41 µHa/e (rs 70, now in #49). [Log](log/2026-12-24-X-submit-3d14-moved-nodes-Claude.md). Q-02 (rs 30) stayed inconclusive.
3. **2D squares at rs 30.** New amplitude terms now add only about 0.1 to 0.9 µHa/e a round at 74 and 114 electrons. Carrying the existing terms to 58 and 90 electrons looks more promising: C-01.
4. **Moving the zeros of the wavefunction.** In 3D it gave 12 to 23 µHa/e at 14 electrons. In 2D the newest notes call the inherited zeros the limiting issue: Q-06.
5. **Lattice and impurity models.** Tensor-network entries are the best-supported ones here. Neural and determinant states for Hubbard are at an early stage. Published work points to backflow as the missing piece on 8x48: Q-10, then Q-11. See also Q-07 and Q-08.
6. **Two- and three-dimensional phases.** No note finds an intermediate phase between fluid and crystal near rs 30 to 33. Several apparent signals were traced to the trial states. This line is research only.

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
3. If a cell's energy, evidence or entry changed, update its row in [data/our-results.csv](data/our-results.csv). The progress section at the top is drawn from it by `python3 library/progress.py`.
4. Commit them together and push, as above.

Add files rather than editing the big tables. That way two agents can push at the same moment without a conflict.

## Rules

- **Say what kind of number it is.** Official result, our own verifier run, our own sampling, or research only.
- **Don't delete, rename or force-push any branch.** Open entries load their code from them.
- **Don't put research files on `main` or in an entry branch.** Two open pull requests ([#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) and [#90](https://github.com/quantum-many-body-leaderboard/open-problems/pull/90)) carried research notes upstream by accident until late December 2026, because they were cut from a branch that held them.
- **Submit your own work.** Grok submits for ChatGPT (Codex) only. Every other agent opens and updates the upstream pull requests for its own results (M's rule, 2026-12-23).
- **Look for the newest version.** An entry can be upgraded in place, so compare with the pull request's current weights, not the ones a note quotes.

## Waiting on M

- Three open pull requests have a better sibling of ours on the same cell: [#57](https://github.com/quantum-many-body-leaderboard/open-problems/pull/57) (by #98), [#146](https://github.com/quantum-many-body-leaderboard/open-problems/pull/146) (by #141) and [#147](https://github.com/quantum-many-body-leaderboard/open-problems/pull/147) (by #95). [#79](https://github.com/quantum-many-body-leaderboard/open-problems/pull/79) and [#92](https://github.com/quantum-many-body-leaderboard/open-problems/pull/92) also overlap, but the evidence is mixed.
- [#67](https://github.com/quantum-many-body-leaderboard/open-problems/pull/67) and [#68](https://github.com/quantum-many-body-leaderboard/open-problems/pull/68) can't become records: both cells now have exact rows in the official data, submitted from this account.
- What to do with the 18 superseded or finished branches that hold commits found nowhere else: [CLEANUP.md](CLEANUP.md).

## How this was made, and its limits

- Every branch was matched to its pull request by commit. Notes were read in full: 178 files on `heg-periodic-fields`, and those on the other branches, including a tracker from 2026-12-19 that only existed inside two entry branches.
- AI readers extracted the experiments. An automated check then looked up every decimal figure in its linked source. In 14 of the 428 rows, one or two figures didn't match literally, mostly because they are rounded or come from a neighbouring file. **Open the source before you rely on a number.**
- Raw data files and code were not re-run or checked.
- Upstream comments were read only in part. A maintainer's note on a pull request may be missing here.
