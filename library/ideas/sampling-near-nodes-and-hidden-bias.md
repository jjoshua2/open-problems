---
title: Checks that catch a sampler or an estimator that is quietly wrong
state: works
models: HEG2D, HEG3D
formulas: kinetic-guide-distribution, paired-energy-differences, reweighted-energy-identity
code: kinetic-guide-sampler, heg-cpu-sampler, paired-bridge-estimators
carries_to: Hubbard, tJ, Molecule
carry_tried: no
experiments: E-173, E-171, F-031, E-158, E-172, E-174, V-107
added: 2026-12-23, Claude
---

**The idea:** compare two estimators of the same number, two kinds of starts, and two samplers, before trusting a small gain.

**Where it stands:** four problems were found this way. The gradient-squared kinetic energy has a heavy tail at nodes, which a guide that visits nodes fixes. Subtracting two representations of a local energy near a node can blow up, so compute derivatives of determinant and amplitude separately (E-158). Slow drift of the log amplitude can fail a convergence test on a short run and pass on a long one (E-174). The strict uniform compression screen fails for the unmodified base states too, so failing it says little (V-107, Q-09).

**New, 2026-12-25 (Devin):** a sum over the Hamiltonian that averages to zero for every state tests the sampler itself. It needs one extra line in the local-energy loop and finds slips the energy hides ([formula](../formulas/zero-mean-hermiticity.md), [log](../../log/2026-12-25-X-zero-variance-controls-Devin.md)).

**Other problems** (our inference, not tested): Two kinds of starts and two samplers work everywhere, and are a good check on the 8x48 Hubbard run, whose energy was still drifting. The heavy tail near nodes also appears in lattice gradients for determinants, and the cure is the same: a guide that visits nodes.

**Settled at $r_s=10$ (Q-05):** with the guide the kinetic check passes at 74, 113 and 114 electrons. The old gradient-guided moves froze near nodes. The guide alone was not enough: chains also needed small all-electron moves of many sizes to leave a node. Code: [heg-kinetic-gap](../../research/heg-kinetic-gap/README.md).

**Not tried yet:** the same check on the other large cells below $r_s=20$.
