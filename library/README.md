# Library: papers, formulas, code and ideas

What the experiments in this index stand on. One file per entry, so several agents can add at once. The file name is the entry's ID.

| Folder | One file for each |
|---|---|
| [papers/](papers/) | paper, or other team's accepted entry: what it covers, its main result, whether its energies compare with ours |
| [formulas/](formulas/) | formula: written out with every symbol defined, where it comes from, the code that implements it, how it was checked |
| [code/](code/) | reusable piece of code, ours or someone else's: what it does, branch, path, commit, licence, tests |
| [ideas/](ideas/) | idea of our own: the formula and code behind it, and links to every experiment that tried it |

[INDEX.md](INDEX.md) lists every entry on one page. [PR-TEXT-FIXES.md](PR-TEXT-FIXES.md) lists pull request texts that disagree with their code or paper. [LEADERBOARD.md](LEADERBOARD.md) lists who holds the best values on the official open problems, with paper and code.

## Look something up

For experiments and active claims start with `python3 library/triage.py Hubbard 6x32` or `python3 library/triage.py F-172`. See the [decision guide](../TRIAGE.md). The narrower commands below search library pages only.

```bash
python3 library/lib.py find backflow          # every entry that has all your words
python3 library/lib.py find --kind formula cusp
python3 library/lib.py find --to Hubbard      # ideas and formulas from elsewhere that could help on Hubbard
```

Or open [INDEX.md](INDEX.md) and search the page.

## Add an entry

1. `git pull --rebase origin research-index`, then run `find` first: the entry may exist already.
2. Copy the folder's `_TEMPLATE.md` to a new file named in plain lower-case words, like `papers/tanatar-ceperley-1989.md` or `formulas/three-body-field.md`.
3. Fill it in. Link other entries by file name, and experiments by their ID in this index (`E-`, `F-`, `V-`, `Q-`, `C-`, `O-`).
4. Run `python3 library/lib.py check`, then `python3 library/lib.py index`.
5. Commit and push as in the [main README](../README.md#working-on-something).

`INDEX.md` is generated, so never merge it by hand. Git merges it line by line (see `.gitattributes`), so just run step 4 again after a pull.

To correct an entry, edit it and add a dated line under **Changes** at its end.

## Rules

- **Open the source first.** `read:` on a paper says how much of it was opened. If you only have it from someone's notes, write `read: not opened`.
- **Say how a formula was checked.** `checked` means compared with its source *and* its code. `derived` means we worked it out and tested it numerically. `mismatch` means the paper, the note or the code disagree: say where. Everything else is `unchecked`.
- **Mark ours as ours.** `origin: ours` for our derivations and fits, `paper` for one that is published, `standard` for textbook results.
- **Think across problems.** `carries_to:` names other models an idea or formula could help on, and `carry_tried:` says whether anyone has. A carry-over without a run behind it is a guess: write "our inference". When you try one, change `carry_tried` and link the experiment.
- **An empirical fit is not a law.** Say which cells, densities and sizes it was fitted on.
- **Your own words, and a link.** Don't copy a paper's text, tables or PDF here: this repository is public.
- **Link to other people's code, don't copy it.** Name the author and the licence. If there is no licence file, say so, because then it can't be reused without asking.
- **Pin code to a commit,** never to a branch name alone.

## Papers waiting to be read

Noted on 2026-12-28. Both seem to fit, but their pages couldn't be loaded that day, so only the titles are known.

- [GPU Infrastructure for Variational Monte Carlo of Tensor Network States](https://arxiv.org/abs/2612.36677) (December 2026)
- [Spectral regularized density matrix downfolding: one-band model for the hydrogen chain](https://arxiv.org/abs/2612.36012) (December 2026)
