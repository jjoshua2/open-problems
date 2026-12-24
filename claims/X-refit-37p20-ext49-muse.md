---
item: X-refit-37p20-ext49-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24
branch: muse-heg2d-refit-37p20-ext49-20261224
---

**Plan:** HEG2D/square_37_P_37_0_20 (upstream PR #47, claimed -46311.895 +- 3.932 uHa/e; listed patunz -46282.65). Retry condition from X-refit-37p20-muse (done, inconclusive): 35-parameter capped family saturated at -46304.9 +- 5.7, 7 above #47 claim; add extension terms. Here: 49-parameter version (8 plane-wave shells, 5 three-body widths 0.8/1.2/2/3/4.5 rs, per-electron cap 0.5*tanh(w/0.5)) seeded exactly from that lane's params-final (extra p/c3 coefficients zero), own C evaluator/sampler adapted from Muse 37p30 kernel49 equations (RS=20), SR rounds on direct samples, fresh direct confirmation, Madelung/Ewald audit, compression/crowded/squeeze/parity/FD/export gates. Searched README/BACKLOG/FAILED/OVERTAKEN/log/claims + library INDEX text (capped-three-body kernels, ewald-energy-madelung-2d-3d); library/lib.py not run (cloned-code execution-risk check), INDEX text search replicated, pushes via GitHub API. No cloned upstream code run; sibling params as data only.

**Gate:** update PR #47 in place only if fresh direct candidate beats #47 claimed -46311.895 by >3 combined SE and gates pass (.npz, no erf/asinh). Else log inconclusive (measured inside bars/below gate), failed (resolved negative), or unresolved (blocked), tagged Muse / Muse Spark 1.3; PR untouched.

**Outcome: inconclusive (Muse, Muse Spark 1.3).** Fresh direct avg(r2..r5) -46311.19 +- 3.29 uHa/e vs PR #47 claim -46311.895 +- 3.932; gate not cleared, PR untouched. Log: log/2026-12-24-X-refit-37p20-ext49-muse-MUSE.md.
