---
item: X-refit-21p40-ext49-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T22:55Z
branch: muse-heg2d-refit-21p40-ext49-20261224
---

**Plan:** Extended 49-parameter capped three-electron SJB refit (8 plane-wave shells, 5 three-body widths, per-electron cap 0.5*tanh(w/0.5)) seeded exactly from PR #39 packaged 35-parameter state (-24499.26+-0.61 uHa/e), SR rounds on direct samples, own C kernel adapted from sibling Muse ext49 equations at N=21 rs40. Searched FAILED/OVERTAKEN/BACKLOG/log/claims + library INDEX text (lib.py not run, cloned index execution-risk; INDEX text replicated).

**Gate:** update #39 in place only if fresh direct gain >3 combined SE and gates pass (parity/FD/Ewald/symmetry/cusp/crowded/squeeze/export). Else log inconclusive/failed/unresolved tagged Muse, PR untouched.

**Outcome: inconclusive (Muse, Muse Spark 1.3).** Paired gains -2.04+-0.56 / +0.80+-0.54, pooled -0.62+-0.39; PR #39 untouched. Log: log/2026-12-24-X-refit-21p40-ext49-muse.md.
