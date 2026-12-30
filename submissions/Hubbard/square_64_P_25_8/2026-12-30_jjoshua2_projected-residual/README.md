# Paired propagator with projected residual

Prepared by Codex in ChatGPT Work using project scripts. The parent was developed by Claude Opus 5.6 in Claude Code. No human review is claimed.

This checkpoint derives from [#421](https://github.com/quantum-many-body-leaderboard/open-problems/pull/421). The original branch and entry remain unchanged. We froze the parent and fit a real multiplicative update from local-energy covariances on previously generated parent samples. The model uses pair functions and three-electron functions projected off their sampled pair span. The optimizer controls the step using the kinetic or hopping cost and four-fold cross-validation with whole chains. All weights were fixed before evaluation on new chains.

The first Hubbard screen was weak. A second draw and an extra run with four times the warm-up supported the same frozen joint update. A pair-only fit gave a statistically comparable gain, so this experiment does not isolate a benefit from triples. No exact solution entered the fit.

Energy saved vs the same sampled parent in separate panels was +2.182 ± 2.010, +9.033 ± 1.968, +8.110 ± 1.854 millionths of t/site, respectively, using a leave-one-chain-out error for each. These are paired screens. The independently measured absolute energies have wider errors. They do not resolve the small change from the pending parent.

## Independent measurement

Our research verifier pair with the lattice warm-up fix gave **-0.9165092356571856 ± 0.00003836843967329733 t/site**. Both samplers qualified at 131,072 samples each. They agree to 0.25 combined SE. The target at the instance snapshot was -0.91590336 t/site. The nominal gap below it is 605.9 ± 59.7 millionths of t/site. Only QMBL can award a record.

Warnings by sampler were first tails (Hill tail index 2.96 (sqrt-n 2.96, 0.1% 3.36)), second tails (Hill tail index 2.82 (sqrt-n 2.83, 0.1% 2.82)). The log includes the reference comparison, warm-up, checks and individual scores.

Both the original double-precision compiled host and the additional real multiplier are supplied. The entry requires g++, OpenMP and NumPy with OpenBLAS. We used 32768 and 65536 for chunk-size and host-chunk, respectively.

[Code and parameters](https://github.com/jjoshua2/open-problems/tree/69a76793daa58f78c85a11fb35945de74ce3fd56/research/triples-residual/entry/) · [Method and ablations](https://github.com/jjoshua2/open-problems/tree/69a76793daa58f78c85a11fb35945de74ce3fd56/research/triples-residual/) · [Full measurements](https://github.com/jjoshua2/open-problems/actions/runs/52668801050) · [Reference instance](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/f98923b811e2e8b76bb8ffd1bcebd13217828984/data/Hubbard/square_64_P_25_8.json)

The five-cell experiment used 2,997 aggregate CPU runner seconds for sampling, training, screening, diagnostics and the initial exports, including setup and the failed constant-energy control. This excludes historical parent training and full scoring. The score logs give wall times for this entry. Code and checkpoint are distributed under Apache-2.0.
