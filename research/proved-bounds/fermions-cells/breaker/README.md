# Referee's check of fermions-cells, 30 December 2026

Verdict: the five stored certificates prove their floors. The LOADER can be fooled by a forged file (see Flaws); no stored file does this.

`./run.sh` repeats everything on a copy in work/.

| Program | What it does | Result |
|---|---|---|
| dump.py, torus.cpp | Expands every entry Z_ij(r) and every used row (as an operator) on the torus itself, or in the box of 7 by 7, with own normal ordering, translations, point operations and spin average; long double | what is left, sum of absolute values: at most 2.9e-13; constants below |
| positive_cells.py | Z(k) at all momenta of the three cells and of all 28 shapes with sides >= 7; own norms and lifts | no cell pays less than it must |
| eigen.py | both sides of the identity in exact interacting eigenstates, operators act on Fock states | 13+1 on 4x4, 14+0 on 4x4, 35+1 on 6x6, 1+1 on 7x8 PA, 2+1 on 7x7: differences below 5e-14; 12 electrons on 4x4 (wrong number): 0.108, as it must be |
| table.py | floors.csv again from floors/*.json, own parser, free energies, linear program | 159 rows, none too high |
| forge.py, forge2.py | forged files | two flaws |

| Certificate | Exact constant | Author's value |
|---|---:|---:|
| P4x4_7_8 | -0.777905465663 | -0.777905465955 |
| P4x8_14_8 | -0.803695588637 | -0.803695588914 |
| P6x6_18_8 | -0.536065773963 | -0.536065774173 |
| n7_U8 | -0.825807746818 | -0.825807746910 |
| n7_U8_tm02 | -0.817850953754 | -0.817850953853 |

Flaws (none touches a stored certificate):
1. `C.lam[0]` is taken as the density multiplier (proof.py `floor`, floors.py `write`, cells.py `best`) but nothing checks that `rows[0] == 0` and that row 0 occurs once. A file with row 0 twice "proves" +0.19 on 8x8 with 1+1 electrons.
2. P4x4_7_8 does not use the density row at all (rows start 2, 3, 6), so its `mu` belongs to another row. With density 0.8438 in q (accepted for 7+7 electrons) cells.py would print -0.769289 instead of -0.777906. Harmless while q["density"] is exactly N / V.

dump.py uses a copy of relax.py for the list of operators and to learn which X, i, r a row belongs to; the check itself does not depend on it. 
