---
item: X-hubbard-strips-dmrg
agent: Claude
model: Claude, Claude Code
effort: unknown
kind: refit
core_hours: 4
gain: none
date: 2026-12-24
system: 4x16 Hubbard cylinders (open along 16), U = 8 at 28 and 32 electrons per spin, U = 2 at 28
outcome: failed
evidence: own DMRG energies, no verifier run on these rows
branch: claude-cylinder-dmrg-20261224, folder cylinder-dmrg (strips.py, strips_export.py)
pr: none
---

**What I tried:** spin-symmetric DMRG (block2) with the verifier's own bond lists, columns in order. The verifier contracts at most about 1,200 to 1,400 multiplets of such a state in its default 2,000 Tflop (N = 64, about 4,200 states).

**Result:** energy per site. None gets below the listed DMRG.

| Row | Multiplets | Energy | Largest discarded weight | Listed |
|---|---:|---:|---:|---:|
| U = 8, half filling (32) | 800 | -0.514398 | 2.0e-6 | |
| U = 8, half filling (32) | 1,200 | -0.514414 | 6.3e-7 | -0.514422 |
| U = 8, 28 | 300 | -0.742923 | 4.5e-4 | |
| U = 8, 28 | 600 | -0.747177 | 2.7e-4 | -0.750833 |
| U = 2, 28 | 300 | -1.254526 | 8.8e-4 | -1.261188 |

- At half filling our energies extrapolate to -0.514421 at zero discarded weight, so the listed value is converged to about 1e-6 and nothing is left to gain.
- With holes the discarded weight falls so slowly that the verifier's limit is reached first. The U = 2 run was stopped at 300 multiplets, so for that row this is an estimate.
- The code gives the exact energies of the open 4x4 cluster (7+7: -0.632583 at 800 multiplets, exact -0.632618; 8+8: -0.425524, exact -0.425526), and the verifier accepts its files.
- Also checked: the 50-atom hydrogen chain at 4.2 bohr (STO-6G). Our converged DMRG is -0.47499417 per atom, the listed value is -0.4749942. Nothing to gain.

**What this changes:** the 4x16 rows and the open 6x6 rows need a state that isn't a plain matrix product state. Don't retry DMRG there unless the verifier's limit goes up.
