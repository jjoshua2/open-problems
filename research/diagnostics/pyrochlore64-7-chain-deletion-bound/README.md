# Deterministic deletion sensitivity from equal-length chain means: pyrochlore64

Retrospective diagnostic, December 30, 2026 UTC. This is an arithmetic consequence of the already-archived full second sampler in [PR #659](https://github.com/quantum-many-body-leaderboard/open-problems/pull/659), not a new experiment, energy estimate, error bar, score or chain deletion. The score includes every draw and the submitted head is unchanged.

## Bound

Let $M$ equal-length chain means be $x_i$, with observed mean $\mu$. Set $y_i=x_i-\mu$. If the reported chain-means standard error is
$$
s=\frac{\sqrt{\sum_i y_i^2/(M-1)}}{\sqrt M},
$$
then deleting any subset $S$ of size $k$, $0<k<M$, shifts the observed mean by at most
$$
|\mu_{-S}-\mu|\le s\sqrt{\frac{(M-1)k}{M-k}}.
$$
Indeed, dot the centered observation vector with $1_S-k/M$; its squared norm is $k(M-k)/M$, while $\sum_i y_i^2=M(M-1)s^2$. Divide the Cauchy bound by the remaining chain count $M-k$. This is a deterministic identity and inequality for the observed equal-size chain means; no independence, normality or mixing assumption enters. In using the archived floating-point diagnostic, the numerical bound is conditional on its reported values. It is not a certified interval about the underlying energy.

## Reproduction on the archived card

The [frozen exchange-sampler card](https://github.com/jjoshua2/open-problems/blob/565bd3bb744d52321b2e4040135c1a1143860f69/research/trained-cubic-magnets/evidence/64-2/second.json) has blob d1bd192aafeec9d99be36da0598522ecd0afcf6c, $M=1024$, $n=64$, mean −0.4983778415280069/site, high-chain fraction exactly $7/1024$, `sigma_chain_means` = `sigma_total` and per-site sigma 0.00003639006401340234. The [pinned estimator](https://github.com/jjoshua2/verifier/blob/248067cfa4da20afa2d92c50c1670c1254aa2b9b/qrec_verify/stats.py#L176-L203) uses sample SD of chain means (ddof=1) divided by sqrt(M). Input file preserves exact printed decimals; `python3 verify.py` computes the squared bound as a rational and rounds its square root upward.

| Reported-input calculation | S·S per site |
|---|---:|
| Maximum absolute shift after any seven chain deletions | 0.000096562651 |
| Worst upward exchange-sampler mean | −0.4982812788770069 |
| Remaining margin vs prior [#632](https://github.com/quantum-many-body-leaderboard/open-problems/pull/632) point −0.49784599 | ≥0.000435288877 |
| Remaining margin vs older [retained-response research point](../../../log/2026-12-29-X-retained-direction-large-Codex.md) −0.49812351 | ≥0.000157768877 |

The older research point's error was flagged unreliable; these are comparisons of observed points, not valid confidence statements. The full research pair in #659 reports −0.49837198 ±0.00002453/site, difference vs #632 0.00052599, versus published target 0.00597198. Do not confuse those two margins.

The second sampler's split log-amplitude R-hat 1.0211 is a warning (energy maximum R-hat 1.0076); the seven flagged chains give a mode-weight heuristic, not measured equilibrium probability. The inequality rules out *observed seven-chain deletion sensitivity* large enough to erase the exchange sampler’s point margin, not systematic bias from unseen modes, poor burn-in or numerical errors. It does not validate tail SE, reclassify diagnostic status, or justify dropping observations. On a finite lattice with fixed finite amplitudes the ideal nonzero-amplitude local-energy distribution has finite support; Hill estimates describe finite-sample heavy-tail behavior and practical variance-estimation risk, not a literal proof of infinite exact variance.

No new jobs, sample trimming, claim, submission edits, or change to the original pair. This retrospective calculation can be reused on other equal-length chains when the chain-means sigma is available, but not directly on weighted, unequal-length or selected chains.
