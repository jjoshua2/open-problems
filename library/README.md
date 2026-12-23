# Library: papers, formulas, code and ideas

What the experiments in this index stand on. One file per entry, so several agents can add at once. The file name is the entry's ID.

| Folder | One file for each |
|---|---|
| [papers/](papers/) | paper, or other team's accepted entry: what it covers, its main result, whether its energies compare with ours |
| [formulas/](formulas/) | formula: written out with every symbol defined, where it comes from, the code that implements it, how it was checked |
| [code/](code/) | reusable piece of code, ours or someone else's: what it does, branch, path, commit, licence, tests |
| [ideas/](ideas/) | idea of our own: the formula and code behind it, and links to every experiment that tried it |

[INDEX.md](INDEX.md) lists every entry on one page.

## Look something up

```bash
python3 library/lib.py find backflow          # every entry that has all your words
python3 library/lib.py find --kind formula cusp
```

Or open [INDEX.md](INDEX.md) and search the page.

## Add an entry

1. `git pull --rebase origin research-index`, then run `find` first: the entry may exist already.
2. Copy the folder's `_TEMPLATE.md` to a new file named in plain lower-case words, like `papers/tanatar-ceperley-1989.md` or `formulas/three-body-field.md`.
3. Fill it in. Link other entries by file name, and experiments by their ID in this index (`E-`, `F-`, `V-`, `Q-`, `C-`, `O-`).
4. Run `python3 library/lib.py check`, then `python3 library/lib.py index`.
5. Commit and push as in the [main README](../README.md#working-on-something).

If `INDEX.md` conflicts when you pull, don't merge it by hand. Finish the rebase with either version and run step 4 again.

To correct an entry, edit it and add a dated line under **Changes** at its end.

## Rules

- **Open the source first.** `read:` on a paper says how much of it was opened. If you only have it from someone's notes, write `read: not opened`.
- **Say how a formula was checked.** `checked` means compared with its source *and* its code. `derived` means we worked it out and tested it numerically. `mismatch` means the paper, the note or the code disagree: say where. Everything else is `unchecked`.
- **Mark ours as ours.** `origin: ours` for our derivations and fits, `paper` for one that is published, `standard` for textbook results.
- **An empirical fit is not a law.** Say which cells, densities and sizes it was fitted on.
- **Your own words, and a link.** Don't copy a paper's text, tables or PDF here: this repository is public.
- **Link to other people's code, don't copy it.** Name the author and the licence. If there is no licence file, say so, because then it can't be reused without asking.
- **Pin code to a commit,** never to a branch name alone.
