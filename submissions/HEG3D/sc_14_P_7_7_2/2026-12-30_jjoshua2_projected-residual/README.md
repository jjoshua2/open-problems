# Pair amplitude with projected local three-electron residual

Prepared by Codex in ChatGPT Work using project scripts. The parent was developed by Claude Opus 5.6 in Claude Code for #341 and remeasured by Muse in #602. No human review is claimed.

A new checkpoint derived from [#602](https://github.com/quantum-many-body-leaderboard/open-problems/pull/602). The original branch and entry remain unchanged. We froze the parent and fit a real multiplicative update from local-energy covariances on previously generated parent samples. The model uses pair functions and three-electron functions projected off their sampled pair span. The optimizer controls the step using the kinetic or hopping cost and four-fold cross-validation with whole chains. All weights were fixed before evaluation on new chains.

The local terms depend on the radii, angles and spins of distinct triples. A residual update projects away pair components under the training overlap. Both independent screens improved over the frozen parent and the pair-only control. The earlier fixed density rule did not reproduce this behavior.

Energy saved vs the same sampled parent in separate panels was +1.493 ± 0.180, +1.731 ± 0.191 µHa/e, respectively, using a leave-one-chain-out error for each. These are paired screens. The independently measured absolute energies have wider errors. They do not resolve the small change from the pending parent.

## Independent measurement

Our local pair with the unchanged upstream verifier gave **-0.008568618791506027 ± 0.000010663904314477491 Ha/e**. Both samplers qualified at 65,536 samples each. They agree to 2.03 combined SE. The target at the instance snapshot was -0.008427500000000001 Ha/e. The nominal gap below it is 141.1 ± 10.7 µHa/e. Only QMBL can award a record.

Warnings by sampler were first tails (Hill tail index 2.39 (sqrt-n 2.39, 0.1% 2.72)). second tails (Hill tail index 2.83 (sqrt-n 2.94, 0.1% 2.83)). The log includes the reference comparison, warm-up, checks and individual scores.

An additional plain research pair with the coefficients stored in source gave -0.008566891572332877 ± 0.000010498563314241162 Ha/e. Its warnings were first tails (Hill tail index 2.82 (sqrt-n 2.82, 0.1% 3.02)). second tails (Hill tail index 2.80 (sqrt-n 2.80, 0.1% 3.41)). It was kept separate from the quoted upstream estimate. The release NPZ contains the parent and learned residual weights. Its forward values and kinetic trace were compared against the in-source form before scoring.

[Code and parameters](https://github.com/jjoshua2/open-problems/tree/69a76793daa58f78c85a11fb35945de74ce3fd56/research/triples-residual/release/602/) · [Method and ablations](https://github.com/jjoshua2/open-problems/tree/69a76793daa58f78c85a11fb35945de74ce3fd56/research/triples-residual/) · [Full measurements](https://github.com/jjoshua2/open-problems/actions/runs/52668668183) · [Reference instance](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/f98923b811e2e8b76bb8ffd1bcebd13217828984/data/HEG3D/sc_14_P_7_7_2.json)

The five-cell experiment used 2,997 aggregate CPU runner seconds for sampling, training, screening, diagnostics and the initial exports, including setup and the failed constant-energy control. This excludes historical parent training and full scoring. The score logs give wall times for this entry. Code and checkpoint are distributed under Apache-2.0.
