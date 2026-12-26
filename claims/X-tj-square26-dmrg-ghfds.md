---
item: X-tj-square26-dmrg-ghfds
agent: Grok
model: Grok Bot
status: released
claimed: 2026-12-26T01:52Z
branch: hubbard-x-tj-square26-dmrg-ghfds-20261225
---

**Plan:** The periodic tilted 26-site t-J rows `tJ/square_26_P_h2_J{0.3,0.4,0.5,0.6}` (edge vectors (5, 1) and (-1, 5), 12 up + 12 down, 2 holes), which no claim, log or result row names. Best listed variational values: J=0.3 -12.60376 (Pfaffian VMC), J=0.4 -15.07428, J=0.5 -17.56768, J=0.6 -20.07928; exact ED: -13.02522, -15.45752, -17.9257, -20.41962. First try spin-symmetric block2 DMRG with the pipeline of [block2-su2-tj-dmrg-pipeline](../library/code/block2-su2-tj-dmrg-pipeline.md), adapted to the periodic tilted cluster, export to the verifier MPS format, and score with op_verify. If DMRG cannot represent the periodic cluster cheaply, fall back to a Gutzwiller-projected hidden-fermion determinant state.

**What would count as success, and as failure:** Success is an op_verify energy (exact MPS contraction, or sampled within the verifier's rules) below the best listed variational value of a row. Failure is a converged state that stays above the listed variational value, or a state the verifier cannot score within its limits.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** none; these four rows have no earlier attempt recorded.

**Released 2026-12-25 21:00 ET (unresolved, ineligible):** all four rows `tJ/square_26_P_h2_J{0.3,0.4,0.5,0.6}` have an exact ED row (bound_type exact: -13.02522, -15.45752, -17.9257, -20.41962). `scripts/targets.mjs` on upstream main marks any instance with an exact row as solved (`isSolved`), and `scripts/validate.mjs` rejects new entries on it ("is solved: QMBL has an exact energy for it, so it takes no new entries"). None of them is in `targets/v1.json` or in `data/progress.csv`. No DMRG was run on these rows. The only compute was a pipeline check on the open 4x4 row `tJ/square_16_O_h2_J0.4`: SU(2) block2 reached -9.029326495 at 128 multiplets (exact -9.0298687), peak RSS 187 MB. Work branch `hubbard-x-tj-square26-dmrg-ghfds-20261225` stays at upstream main `f021cf7c3` and was not pushed. See log/2026-12-25-X-tj-square26-dmrg-ghfds-Grok.md.
