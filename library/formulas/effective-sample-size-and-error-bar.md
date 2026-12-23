---
title: Autocorrelation time, effective sample size and the reported error bar
origin: paper
source: vehtari-2021
models: all
status: checked
checked_how: Claude 2026-12-23: verifier code run on 256 chains with a known autocorrelation time of 4.000 (gave 3.981), and compared with Eqs. 10-13 of the paper
code: verifier-gates-and-decision
experiments: E-130
added: 2026-12-23, Claude
---

$$
\tau=1+2\sum_{t\geq1}\rho_t=-1+2\sum_{k}\left(\rho_{2k}+\rho_{2k+1}\right),\qquad ESS=\frac{S}{\tau},\qquad \sigma_{mean}^2=\frac{\mathrm{Var} \tau}{S}
$$

**Symbols:** $\tau$ is the factor by which the variance of the mean grows, 1 for independent draws. NetKet's `tau_corr` is $(\tau-1)/2$, so 0 for independent draws. The sum stops at the first negative pair and pairs may not increase (Geyer). $\rho_t$ combines all chains, so it also sees chains that disagree.

**What the verifier reports:** the **largest** of three standard errors:

1. variance times $\tau$,
2. automatic blocking of all chains laid end to end,
3. spread of the chain means over $\sqrt{M}$.

A ratio above 1.5 between them only warns. The second scatters by tens of percent even on clean data (1.36 in our test), so a warning alone is no alarm.

**Targets:** bulk ESS 10000 and tail ESS 1000. Below them the gate warns and never fails.

**In the code:** [stats.py](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/stats.py#L75-L121), [three errors](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/stats.py#L176-L194).
