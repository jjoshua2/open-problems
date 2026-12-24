# Reports for QMBL

Corrections to published rows on [qmbl.org](https://qmbl.org), and exact energies for seven open problems. They go to `quantum-many-body-leaderboard/quantum-many-body-leaderboard` as issues. The first four are there since 24 December 2026, as issues 46 to 49. The fifth is a draft and has not been sent.

In each numbered file the first line is the title and everything from line 3 on is the body. The headings of 2 to 5 are those of QMBL's own form for a row, as its CONTRIBUTING.md asks for issues opened through the API. Report 1 is free text: QMBL takes new results as pull requests to Open Problems, and the entry check there has no place for an exact solution, so the report also asks how to enter it.

| File | What it says |
|---|---|
| `1-exact-dots.md` | Exact energies of seven two-electron quantum dots |
| `2-fluid-boundary.md` | 147 fixed-node rows of 3D fluids behave like averages over boundary conditions, not like the Gamma point |
| `3-hydrogen-102.md` | The 102-atom hydrogen chain at 1.4 bohr has the 70-atom energy per atom |
| `4-58-electrons-1989.md` | The 1989 fixed-node rows for 58 electrons are too low, as the 1993 paper says |
| `5-crystals-128.md` | Draft. Two crystal energies of 128 electrons, at rs 110 and 200, are about 1% too low to be possible |

With a logged-in `gh`, in this folder:

```
for f in 5-*.md; do        # 1 to 4 went out the same way
  tail -n +3 "$f" > /tmp/body.md
  gh api repos/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues -f title="$(head -n 1 "$f")" -F body=@/tmp/body.md -f 'labels[]=submission' --jq .html_url
done
```

Every number was compared with the live table on 2026-12-24.
