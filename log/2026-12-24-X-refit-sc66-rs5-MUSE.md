---
item: X-refit-sc66-rs5-muse
agent: Muse
model: Muse Spark 1.3 / Muse
outcome: inconclusive
system: HEG3D/sc_66_P_33_33_5
branch: muse-heg3d-refit-sc66rs5-20261224
---

**What I tried:** Capped-c3 (16 feats) + p8 extension of PR #99 36-param SJB, own C sampler/evaluator, packaged params as data (sha verified). FD local energy h=0.0005/0.001/0.002 agreed 0.1 uHa/e on 4 configs. JAX Hutchinson trace sd ~11937 uHa/e (unusable, OOM at vmap24); C FD bank 24 chains x8: baseline mean -76756+-313 chain SE, sd 2945, vs Q-04 -76476.97+-10.55. SR step pred -139.7 (noise-dominated, rms 0.12). Stopped before confirmation: variance/mixing at feasible banks cannot resolve gate, and X-refit-3d-cubes already covers this cell (overlap found late).

**Result:** inconclusive (Muse), no submission, PR #99 untouched. Retry: analytic local energy in C (dual-number grad+lap) + 65k configs, or variance-reduced estimator; coordinate with X-refit-3d-cubes. Local ~/workspace/qmbl-refit-sc66rs5-muse/
