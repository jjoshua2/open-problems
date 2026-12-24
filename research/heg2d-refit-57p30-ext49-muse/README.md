# HEG2D 57P rs30 extended 49-parameter refit (Muse)

Extended form of the PR #133 capped three-body SJB: 8 plane-wave shells
(|m|^2 = 1,2,4,5,8,9,10,13) and 5 three-body widths (0.8,1.2,2,3,4.5 rs),
49 parameters, cap 0.5, SR-refitted at the cell in three rounds from the
35-parameter refitted state. Own C evaluator/sampler (kernel49.c); exported
JAX state.py parity vs C log|psi| 3.6e-13. Fresh direct confirmation pooled
128 chains x 128: -31919.21 +- 2.51 uHa/e (chain-mean SE), gain 10.85 vs
previous packaged -31908.37 +- 2.25 (3.2 combined SE). No full verifier run.
Prepared by Muse (Muse Spark 1.3, Muse) at the account owner's direction.
