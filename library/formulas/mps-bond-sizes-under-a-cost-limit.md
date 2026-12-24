---
title: Choosing the bond sizes of a matrix product state under a cost limit
origin: ours
source: 
models: J1J2, tJ, Hubbard, Heisenberg, TFIsing
status: checked
checked_how: Claude 2026-12-24: used on the 8x16 J1-J2 cylinder (log X-cylinder-dmrg); the predicted cost, 1,930 Tflop, came out as 1,940 after the final sweeps
code: 
experiments: 
added: 2026-12-24, Claude
---

$$
\min_{\{\chi_b\}}\ \sum_b w_b(\chi_b)\quad\text{with}\quad C\sum_b \chi_b^3\le L
\quad\Rightarrow\quad \text{keep a state at bond } b \text{ when } \lambda \ge \mu\,\chi_b^2
$$

**Symbols:** $\lambda$ the weight (squared Schmidt value) of one state at bond $b$, $\chi_b$ the number of states kept there, $w_b$ the weight dropped, $L$ the verifier's limit (2,000 Tflop by default), $\mu$ one number for the whole chain, found by bisection. A spin multiplet of spin $S$ is $2S+1$ states, so it should be judged by its weight per state, $w/(2S+1)$. block2 ranks by the total weight of a multiplet; that costs little (see the table).

**Why:** the verifier's cost goes with the number of $S^z$ states cubed, bond by bond, while DMRG normally keeps the same number of multiplets everywhere. On a cylinder the entanglement swings within each column, and the ends need less.

**Test, 8x16 cylinder, J2 = 0.5, from a state with 1,000 multiplets (3,058 Tflop):**

| choice | cost (Tflop) | dropped weight, sum over bonds |
|---|---|---|
| 750 multiplets everywhere | 1,242 | 6.0e-4 |
| 3,072 states everywhere, best ones | 1,515 | 3.2e-4 |
| best choice, by weight per state | 1,950 | 1.36e-4 |
| same rule with block2's ranking | 1,930 | 1.69e-4 |

After two two-site and four one-site sweeps at the last choice, the total energy is -253.71876 against -253.72310 for the large state.

**How to run it:** `spec.py` (spectrum by spin), `alloc.py` (bond sizes), then `cyl.py export` with `BONDS=` on branch `claude-cylinder-dmrg-20261224`, folder `cylinder-dmrg`. In block2 the sizes go in through `DMRG.site_dependent_bond_dims`. Set them in the one-site sweeps too, or the bonds grow back.

**Where it could help next:** the J1-J2 states already entered use one size at every bond and 1,440 of the 2,000 Tflop at 10x10.
