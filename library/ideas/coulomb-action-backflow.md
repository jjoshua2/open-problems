---
title: Repeat the backflow field and pay for it with one imaginary time
state: mixed
models: HEG2D
formulas: imaginary-time-displacement-amplitude, imaginary-time-local-flow, effective-time-density-scaling
code: mapped-state-adapter, guided-block-sampler
carries_to: HEG3D, Hubbard
carry_tried: no
experiments: E-044, E-045, E-043, V-044, V-045, V-046, V-047, V-050, F-046, F-048, F-049, F-050, F-053
added: 2026-12-23, Claude
---

**The idea:** once a good displacement field is known, apply it several more times. The amplitude for the extra steps needs no fit: the Coulomb energy times an effective time, minus the free-particle cost of the displacement with the same time.

**Where it stands:** the physical potential replaces the six fitted pair coefficients at equal depth, and that result repeated. The gain over the state without extra steps is less certain: it was large in some samples and unresolved in others. Five to eight steps are useful, twelve are not. Scale the squared displacement with the total strength, not its square. Neither updating the amplitude along the path nor adding the missing divergence helped. The best state has never been sampled directly on its own.

**Other problems** (our inference, not tested): The principle is general: a short imaginary-time step tells you both the motion and its price. On Hubbard the same principle gives [propagator backflow](../formulas/propagator-backflow.md), where a published preprint reports gains over Jastrow-backflow (Q-11). There the Coulomb potential becomes a local field from double occupancy, and hopping replaces the free-particle cost.

**Not tried yet:** a direct run of the eight-step state from spread and squeezed starts. An explanation for why the field is about 1.5 times stronger than the projected gradient says.
