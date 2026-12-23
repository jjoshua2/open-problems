---
title: Screen a state for hidden clusters by the mean response to squeezing
state: open
models: HEG2D, HEG3D
formulas: compression-gate
code: compression-screen-standalone, verifier-electron-gas-scorer
carries_to: Hchain, Molecule
carry_tried: no
experiments: V-107, F-095, F-097, F-141
added: 2026-12-23, Claude
---

**The idea:** the old screen (no positive value on any random configuration) fails correct states. Use what theory guarantees: under the right sampling the **mean** response is at most 0 at every squeeze. Compare with free electrons to see how much of it is trivial.

**Where it stands:** it separates the known bad displacement term from good toy states at 26 and 52 electrons (Q-09, [log](../../log/2026-12-23-Q-09-MUSE.md)). The bad term passes when its own chain has already fallen into the cluster, which is correct: the test is about samples and state together. It is not the official gate and passing it proves nothing about that gate.

**Other problems** (our inference, not tested): The bound on the mean holds for any continuous coordinates. A lattice has no squeeze, but any map of configurations onto themselves has the same bound, for example shifting the stripe by one site.

**Not tried yet:**

- real entry states with their own samples,
- the official gate run on the same samples, side by side. It needs no NetKet, only numpy and JAX, so there is little reason not to use it directly,
- pair and triple squeezes. The official gate has pairs, nobody has triples, and a cluster of three is the known gap.
