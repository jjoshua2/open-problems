---
title: Extra amplitude terms that leave the nodes alone
state: mixed
models: HEG2D
formulas: particle-label-splits, amplitude-response-derivatives
code: response-polynomials
carries_to: Hubbard, tJ
carry_tried: no
experiments: E-030, E-033, E-042, V-032, V-033, F-035, F-036, F-047
added: 2026-12-23, Claude
---

**The idea:** multiply by a positive factor built from density-wave powers, three-wave products, local angular moments or crystal-orientation features.

**Where it stands:** zero-momentum triples of charge waves gave a clear gain over pair terms, and twelve of them, fitted with the pair terms, kept more than half of it. Terms suggested by the classical crystal instability, extra charge shells and orientation features did not help. Once the squared displacement is in the state, more angular moments add little.

**Other problems** (our inference, not tested): The rule is that amplitude terms run out, and then the nodes are the limit. Check on a lattice by fitting the best possible positive factor on one small exact cell and seeing what error is left.

**Not tried yet:** the twelve triples on a state that already has the capped, repeated layers.
