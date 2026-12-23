---
title: Difference of gains cannot beat marginal error bars; direct paired difference sizing
origin: ours
source:
models: HEG2D, all VMC
status: derived
checked_how: algebra min Var(X-Y)=(|sx|-|sy|)^2 at rho=1; applied E-079/E-080 rs50, Muse 2026-12-23
code:
experiments: O-18, E-079, E-080
carries_to: Hubbard, tJ
carry_tried: no
added: 2026-12-23, Muse
---

$$\mathrm{SE}_{X-Y}^2=s_X^2+s_Y^2-2\rho s_Xs_Y\ge (|s_X|-|s_Y|)^2,\qquad M=(s_{\rm now}/(d/2))^2$$

**Symbols:** X,Y gains vs common reference, d observed direct difference, M sample multiplier for 2-sigma if d persists.
**Holds when:** marginal SEs are for same estimators; direct paired difference estimator can have smaller SE than difference-of-gains and must be sized separately.
**In the code:** research/o18-refit-compare/analysis.py on o18-refit-compare-muse.
**Other problems** (our inference, not tested): any refit-vs-refit comparison.
