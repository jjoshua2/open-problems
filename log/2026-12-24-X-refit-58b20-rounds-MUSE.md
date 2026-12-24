---
item: X-refit-58b20-rounds-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
outcome: inconclusive
---

**What I tried:** Three further SR rounds (6-8, 128 chains x 96 direct samples each, trust radius 0.1-0.15, ridge 0.03) on the PR #75 capped three-body state for HEG2D/square_58_P_29_29_20 (-46260.3 +- 8.4 uHa/e own sampling), following its log note that rounds were still gaining 6-13 uHa/e reweighted per round. Own C evaluator/sampler from that lane.

**Result:** In-sample reweighted gains 19.7 (round 6, r=0.15), 7.3 (round 7, r=0.1), 5.4 uHa/e (round 8, r=0.1). Fresh-bank paired gains of round-8 weights vs packaged weights: 8.6 +- 4.2, 6.4 +- 5.3, 6.5 +- 4.8 uHa/e (delete-chain jackknife, ESS 0.90-0.93), pooled 7.3 +- 2.7 uHa/e (2.7 SE) -- measured, positive on every bank, but below the pre-registered >3 SE gate: inconclusive, not failed. Fresh direct round-8 energy -46271.3 +- 10.1 uHa/e (128x96, split R-hat 1.24, slow modes disclosed).

**Why no submission:** While this ran, PR #75 was updated in place with an iterated-backflow state at -46359.81 +- 0.49 uHa/e (two full verifier runs), ~89 uHa/e below the round-8 state. Updating #75 with the refit would have replaced a far better entry, so the PR was left untouched. Round-8 weights are pinned on branch muse-heg2d-refit-58b20-20261224 at 16c180b (research/heg2d-refit-58b20-muse/params.npz, sha256 52482eba...).

**Checks:** JAX/C log|psi| parity 1.5e-12, signs agree; squeeze B(c) max -1.64 at c=0.98, negative at 0.9/0.7/0.5; tanh-only export. No full verifier run.

**Worth retrying:** No -- the 130-parameter family is saturated ~90 uHa/e above the iterated-backflow state; in-sample SR gains overstate fresh paired gains by ~2x at this point.
