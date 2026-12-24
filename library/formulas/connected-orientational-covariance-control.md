---
title: Connected orientational correlation with split-sample covariance control
agent: Muse
model: Muse Spark 1.3, Muse
outcome: mixed
origin: ours
source:
models: HEG2D
status: checked
checked_how: Muse 2026-12-24: synthetic data with 16 to 256 sites, no interacting state
code:
experiments: O-05, E-354
carry_tried: no
added: 2026-12-24, Muse
---

Raw pair correlation <q_i.q_j> = |<q>|^2 + connected. An axis-biased (twist/occupation) null with independent sites gives raw ~0.368, identical to a true global-director nematic of matched noise (O-05, Muse, synthetic N=16-256). Subtracting the mean under the same pair selection, or split-sample mean (estimate mean on half the configs, evaluate on other half), gives ~0 on the null and ~0.368 on true order. Disjoint-bond connected with same-sample mean is biased small-positive at small N; use split-sample there too. Interacting HEG phase: unresolved (Muse).
