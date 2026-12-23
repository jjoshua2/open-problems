---
title: Alternate node and amplitude steps, or solve them together
state: mixed
models: HEG2D, HEG3D
formulas: amplitude-step-and-block-solve, reweighted-energy-identity, paired-energy-differences
code: amplitude-and-node-optimizers, paired-bridge-estimators
carries_to: Hubbard, tJ
carry_tried: no
experiments: V-105, E-152, E-153, E-154, E-150, E-151, E-157, E-149, F-111, F-138, F-139
added: 2026-12-23, Claude
---

**The idea:** nodes and amplitude pull on each other, so a joint solve should beat alternating steps.

**Where it stands:** on paper yes, on fresh chains no. The coupling is so strong that the joint solve also amplifies noise. Alternating stays the default. A direct solve with a capped coupling is a cheap improvement over many sweeps (E-157). More detailed curvature, shrinkage of noisy modes and full eigenproblems made no reliable difference. Only move old coefficients along the response to a new term, never retrain all of them on a short bank (F-111). Orbitals and amplitudes swapped alone show how much depends on the match (E-154).

**Other problems** (our inference, not tested): The same choice exists for orbitals against Jastrow. Alternate first, and treat a joint solve that forecasts a large gain with suspicion until fresh chains confirm it.

**Not tried yet:** constraining single unresolved modes directly while leaving the others free. The unsymmetrized estimator described in [linear-method-joint-step](../formulas/linear-method-joint-step.md).
