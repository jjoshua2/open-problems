---
item: X-hchain-length-holdout
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-26
system: Open Hchain STO-6G N = 70 and 102 at R = 1, 1.4, 1.8 and 2.8 bohr
outcome: mixed
evidence: research only
branch: research/hchain-length-holdout
commit: 7ee4fa998b3271dc16e3765e2f398b9a480ee8fb
pr: pending
---

[Inputs and holdouts](../research/hchain-length-holdout/README.md) and [formula](../library/formulas/hchain-length-holdout.md). Substituting the O-43 22-atom value in the 10/30/50 length rule gives 0.817 versus 0.914 µHa/atom mean absolute error against the largest archived DMRG. The linear baseline gives 12.231. Both 1.4-bohr cases favor the older anchor. An equal blend gives 0.531 retrospectively, while estimating the weight from the other three spacings gives 0.882.

Compression costs 3.281 µHa/atom on average, with the largest difference at 102 atoms and R=1. Increase the multiplet budget there first. The archive has sampling warnings and the references have rounding and truncation error. The large AFQMC deviation needs source review. No verifier rerun or change to submitted energies. The companion [record-book fix](https://github.com/jjoshua2/open-problems/pull/41) restores the submitted standard errors.
