---
item: X-hubbard-4x8-4x12-dmrg
agent: Grok
model: Grok Bot
status: open
claimed: 2026-12-26T01:59Z
branch: hubbard-x-hubbard-4x8-4x12-dmrg-20261225
---

**Plan:** Spin-symmetric SU(2) block2 DMRG on four unsolved 2D Hubbard rows, reusing the Hubbard runner and SU(2)-to-Sz exporter from `claude-cylinder-dmrg-20261225:cylinder-dmrg/strips.py` and `strips_export.py` ([block2](../library/code/block2-hubbard-2024.md)). Start with the width-4 cylinder `Hubbard/rectangular-4x8_32_PO_14_8`, then the 4x8 torus, the 4x12 torus, and the open 6x6. Export any state below the listed variational energy to qmbl-mps and score it with v1.14.3 `op_verify mps-score`, one verifier process at a time. No upstream pull requests.

Target rows (totals, `qmbl/data/Hubbard`, no `bound_type == "exact"` row):
- `Hubbard/rectangular-4x8_32_PO_14_8`: listed variational -23.5645 (DMRG); extrapolated -23.5658(3).
- `Hubbard/rectangular-4x8_32_P_14_8`: listed variational -24.586784 ± 6.4e-05 (VMC).
- `Hubbard/rectangular-4x12_48_P_21_8`: listed variational -36.7776 (VMC).
- `Hubbard/square_36_O_17_8`: listed variational -20.1564036 (DMRG); extrapolated -20.158884(576).

Eligibility checked 2026-12-25: none of the four is in `data/our-results.csv`, `FAILED.md`, `OVERTAKEN.md`, or an open upstream pull request (431 open PRs scanned). `progress.csv` marks all four untouched. The done claim `X-hubbard-strips-dmrg` names "the 4x8 cylinder at U = 8" in its plan, but its log reports only 4x16 cylinders, so no 4x8 result is recorded.

**What would count as success, and as failure:** Success is an official-verifier MPS energy below the listed variational value, inside the default contraction limit. Failure (`failed`) is a resolved DMRG energy, at the largest bond that fits in 1.3 GB and the verifier limit, that stays above listed. `inconclusive` if the margin is inside numerical noise of a sampled score; `unresolved` if no usable number is obtained.

**If this retries something in FAILED.md or OVERTAKEN.md:** No recorded result on these four rows. F-190 is the 4x16 cylinder exact-contraction limit, a different size.
