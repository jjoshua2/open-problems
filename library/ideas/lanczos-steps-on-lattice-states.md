---
title: Lanczos steps to repair what the trial state misses
state: mixed
models: Hubbard, tJ
formulas: hopping-exchange-krylov-basis
code: tj-krylov-basis-state
carries_to: J1J2, Heisenberg, HEG2D
carry_tried: no
experiments: E-131, E-133, E-134
added: 2026-12-23, Claude
---

**The idea:** apply $1+\alpha H$ (or two steps) to a good trial state. The Hamiltonian adds the missing correlation, signs included.

**Where it stands:** on 3x3 the first step removes 40 percent of the energy gap and each later one about a quarter of what is left, but steps never leave the symmetry sector of the start: from a wrong sector the energy looks better while the overlap with the ground state stays exactly zero. So the starting state must have the right symmetry. It works well on t-J, see [the split version](split-hopping-and-exchange-steps.md).

**Other problems** (our inference, not tested): Published for J1-J2 with neural states, untried by us. In the continuum the same step makes the squared Hamiltonian diverge at contacts and nodes, so use a small bounded step instead of a full one.

**Not tried yet:** our stripe state on Hubbard with one step. The cost is one local energy per amplitude, so a fast kernel must come first (Q-08, O-39).
