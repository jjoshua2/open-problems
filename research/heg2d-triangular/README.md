# 2D electron gas in a triangular cell: iterated backflow, one determinant

Prepared by an AI system (Claude), not checked by a person.

The state and trainer of `qmbl-heg2d-pair-motion` (branch `claude/project-thread-bxribi`, commit f9bc25aa) with the cell made general: `instance['lattice']` is `square` or `triangular`. Changed are the periodic images (a triangular lattice as a rectangular one plus its copy at the centres), the waves, the Ewald sum of the compiled engine, the wrapping of positions and the random starts. The terms of opposite spins still assume a square cell.

Check (`train/test_engine.py`, 91 electrons at rs 30): the compiled engine agrees with the plain JAX functions to 3e-12 in log|psi| and 2e-13 in the gradients, and the local energy to 5e-14 Ha, with the verifier's own Ewald sum in the reference.

A half-filled outer shell is possible for one spin: 16 electrons in the triangular cell, 13 in closed shells and 3 on waves at 120 degrees (`_open`, `open_det` in `state.py`). The state takes the real part of that determinant, a sum of four real ones. The compiled engine agrees with the JAX functions to 5e-13 in log|psi| and to 2e-15 Ha in the local energy.

`pocket.py` and `crowd.py` here test the averaged numbers, which are the ones exported. Earlier versions tested the last step of the training.

`train91_rs30.npz`: 91 electrons at rs 30 after 15 ordinary steps and a few Newton steps, about -31939.5 +- 0.3 in training, 3.4 above the best listed value (-31942.90 +- 0.12). It is a start for other sizes at rs 30.

`train91_rs40.npz`: 91 electrons at rs 40 after 15 ordinary and 20 Newton steps, about -24438.3 +- 0.3 in training, 3.7 above the best listed value (-24442.02 +- 0.08).

For values alone the engine now takes the determinant by blocked elimination (`lu.hpp`) instead of the inverse: 0.25 ms instead of 0.46 for 169 electrons in double precision on 4 cores.
