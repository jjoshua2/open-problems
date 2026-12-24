# 2D electron gas in a triangular cell: iterated backflow, one determinant

Prepared by an AI system (Claude), not checked by a person.

The state and trainer of `qmbl-heg2d-pair-motion` (branch `claude/project-thread-bxribi`, commit f9bc25aa) with the cell made general: `instance['lattice']` is `square` or `triangular`. Changed are the periodic images (a triangular lattice as a rectangular one plus its copy at the centres), the waves, the Ewald sum of the compiled engine, the wrapping of positions and the random starts. The terms of opposite spins still assume a square cell.

Check (`train/test_engine.py`, 91 electrons at rs 30): the compiled engine agrees with the plain JAX functions to 3e-12 in log|psi| and 2e-13 in the gradients, and the local energy to 5e-14 Ha, with the verifier's own Ewald sum in the reference.
