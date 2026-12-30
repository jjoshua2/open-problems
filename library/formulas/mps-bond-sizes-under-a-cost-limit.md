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

**Symbols:** $\lambda$ the weight (squared Schmidt value) of one state at bond $b$, $\chi_b$ the number of states kept there, $w_b$ the weight dropped, $L$ the verifier's limit (2,000 Tflop by default), $\mu$ one number for the whole chain, found by bisection. A spin multiplet of spin $S$ is $2S+1$ states, so it should be judged by its weight per state, $w/(2S+1)$. block2 ranks by the total weight of a multiplet unless `TruncationTypes.Reduced` is set. The per-state ranking is better at the same cost (second table).

**Why:** the verifier's cost goes with the number of $S^z$ states cubed, bond by bond, while DMRG normally keeps the same number of multiplets everywhere. On a cylinder the entanglement swings within each column, and the ends need less.

**Test, 8x16 cylinder, J2 = 0.5, from a state with 1,000 multiplets (3,058 Tflop):**

| choice | cost (Tflop) | dropped weight, sum over bonds |
|---|---|---|
| 750 multiplets everywhere | 1,242 | 6.0e-4 |
| 3,072 states everywhere, best ones | 1,515 | 3.2e-4 |
| best choice, by weight per state | 1,950 | 1.36e-4 |
| same rule with block2's ranking | 1,930 | 1.69e-4 |

After two two-site and four one-site sweeps at the last choice, the total energy is -253.71876 against -253.72310 for the large state.

**Ranking per state, 8x8 at J2 = 0.8, all cut from one state with 1,500 multiplets (2026-12-30, [log](../../log/2026-12-30-X-j1j2-sq64-bond-sizes-Claude.md)):**

| ranking | cost (Tflop) | energy per site |
|---|---|---|
| total weight, block2's default | 1,957 | -0.5055039827 |
| weight per state | 1,861 | -0.5055059250 |
| weight per state, sizes for 2,070 | 1,975 | -0.5055106370 |

The real cost ends 3 to 5% under the target with this ranking, so aim for 2,045 to 2,070 and check it with `pkcost.py`.

**How to run it:** `spec.py` (spectrum by spin), `alloc.py` (bond sizes), then `cyl.py export` with `BONDS=` and `TRUNC=Reduced` on branch `claude-cylinder-dmrg-20261230`, folder `cylinder-dmrg`. In block2 the sizes go in through `DMRG.site_dependent_bond_dims`. Set them in the one-site sweeps too, or the bonds grow back.

**Where it helped:** all our J1-J2 squares with open edges, 8x8 to 12x12. The gains are 1e-5 to 2e-5 per site at 8x8, 2.5e-5 to 1.0e-4 at 10x10 and 2.1e-4 to 3.1e-4 at 12x12, where the old states were the smallest ([12x12 log](../../log/2026-12-30-X-j1j2-sq144-bond-sizes-Claude.md)).
