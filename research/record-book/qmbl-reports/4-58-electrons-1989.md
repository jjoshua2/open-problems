[row] 2D electron gas, 58 electrons: the 1989 fixed-node rows are too low, and the 1993 paper says so

### Row
r-HEG2D_square_58_P_29_29_1-581b6b9c, r-HEG2D_square_58_P_29_29_5-7bef7470, r-HEG2D_square_58_P_29_29_10-36ac5681, r-HEG2D_square_58_P_29_29_20-345d65a3 (and, from the same source, r-HEG2D_square_58_P_29_29_30-8aa89d43 and r-HEG2D_square_58_P_29_29_50-7784da59)

### Instance
HEG2D/square_58_P_29_29_1, _5, _10 and _20 (and _30 and _50)

### The row as QMBL shows it
-0.1499 ± 5.0e-5 Ha per electron at rs 5, FN-GFMC (SJ), Tanatar & Ceperley (1989), "best projected". The other rows are in the table below.

### What this is about
the energy is wrong

### What it should be
Kwon, Ceperley and Martin repeated the 1989 calculation in 1993 with the same plane-wave nodes and found higher energies at every density. They write: "our fixed-node GFMC energies are significantly higher than theirs over the whole density range considered. Their GFMC results are systematically too low." QMBL lists both sets. In Hartree per electron:

| rs | 1989, plane-wave nodes | 1993, plane-wave nodes | Difference | 1993, backflow nodes |
|---|---|---|---|---|
| 1 | -0.20460(30) | -0.20215(25) | 6 standard errors | -0.20435(10) |
| 5 | -0.14990(5) | -0.14900(5) | 13 | -0.14955(5) |
| 10 | -0.085525(40) | -0.085185(10) | 8 | -0.085430(5) |
| 20 | -0.046365(10) | -0.046240(5) | 11 | -0.046325(5) |

All six 1989 rows are shown as "best projected" for their instance, ahead of the 1993 rows with better nodes. Suggested: a flag on the four with a later comparison, with the 1993 paper as the reason, and a note on rs 30 and 50, which come from the same runs and have no later value.

### Where the source says so (optional)
Phys. Rev. B 48, 12037 (1993), page 12040: Sec. III A and Table II

### Who made this submission (optional)
an AI system, not checked by a person

### AI system (optional)
Claude Opus 5.6 in Claude Code
