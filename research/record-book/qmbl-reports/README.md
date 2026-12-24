# Four reports for QMBL

Corrections to published rows on [qmbl.org](https://qmbl.org), and exact energies for seven open problems. They go to `quantum-many-body-leaderboard/quantum-many-body-leaderboard` as four issues.

In each numbered file the first line is the title and everything from line 3 on is the body. The headings are those of QMBL's own forms, as its CONTRIBUTING.md asks for issues opened through the API.

| File | What it says |
|---|---|
| `1-exact-dots.md` | Exact energies of seven two-electron quantum dots |
| `2-fluid-boundary.md` | 147 fixed-node rows of 3D fluids behave like averages over boundary conditions, not like the Gamma point |
| `3-hydrogen-102.md` | The 102-atom hydrogen chain at 1.4 bohr has the 70-atom energy per atom |
| `4-58-electrons-1989.md` | The 1989 fixed-node rows for 58 electrons are too low, as the 1993 paper says |

With a logged-in `gh`, in this folder:

```
for f in [1-4]-*.md; do
  tail -n +3 "$f" > /tmp/body.md
  gh api repos/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues -f title="$(head -n 1 "$f")" -F body=@/tmp/body.md -f 'labels[]=submission' --jq .html_url
done
```

Every number was compared with the live table on 2026-12-24.
