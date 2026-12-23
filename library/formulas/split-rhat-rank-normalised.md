---
title: Rank-normalised split R-hat
origin: paper
source: vehtari-2021
models: all
status: checked
checked_how: Claude 2026-12-23: verifier code compared with Eqs. 1-4, 14 and 15 of the paper, and run on 256 synthetic chains with a known spread between chains
code: verifier-gates-and-decision
experiments: E-174, F-144, E-130
added: 2026-12-23, Claude
---

$$
\hat R=\sqrt{\frac{\frac{n-1}{n}W+\frac{B}{n}}{W}},\quad
W=\frac1m\sum_js_j^2,\quad B=\frac{n}{m-1}\sum_j(\bar z_j-\bar z)^2,\quad
z=\Phi^{-1}\left(\frac{rank-3/8}{S+1/4}\right)
$$

**Symbols:** every chain is cut into two halves first, giving $m$ half chains of $n$ draws and $S=mn$. $z$ replaces each draw by the normal score of its rank among all draws. "Folded" does the same with $|x-\mathrm{median}|$. The reported value is the larger of the two.

**Verifier limits:** at most 1.01 passes, at most 1.05 warns, above fails. It takes the maximum over the local energy **and** $\ln|\psi|$. The second is usually the one that fails.

**Rule of thumb** (tested): if chain means differ with a standard deviation of $\alpha$ times the spread inside a chain, $\hat R\approx\sqrt{1+\alpha^2}$. The 1.05 limit is $\alpha=0.32$, and 1.01 is $\alpha=0.14$. For stationary chains with autocorrelation time $\tau$ (counted in recorded draws), $\hat R\approx\sqrt{1+(\tau-1)/n}$ with $n$ the length of a half chain. So 1.05 needs $n\geq10(\tau-1)$ and 1.01 needs $n\geq50(\tau-1)$.

**Consequence:** a budget of 4096 samples over 128 chains gives 32 draws a chain and 16 a half. With $\tau$ above about 2.6 recorded draws it must fail, whatever the state. A failed short run says little about the state (E-174). More chains do not help, longer ones do.

**In the code:** [stats.py](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/stats.py#L41-L72).
