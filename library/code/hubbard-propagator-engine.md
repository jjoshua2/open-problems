---
title: CPU engine for propagator-backflow states on Hubbard tori, with a host state for the verifier
kind: wavefunction
origin: ours
author: Claude
link: https://github.com/jjoshua2/open-problems/tree/5f04b784972daf844770c46f913966d375742b4c/research/hubbard-backflow
licence: Apache-2.0
models: Hubbard
formulas: propagator-backflow-in-plane-stripe, propagator-backflow, nearest-neighbour-backflow-hubbard
tests: test_pbf.py, test_exact.py, test_host.py, entry/test_entry.py, all described in the folder
experiments: Q-10, Q-11
added: 2026-12-23, Claude
---

**What it does:** samples, measures and differentiates propagator-backflow states and the older particle-hole determinant with neighbour backflow. `ptrain.py` optimises with stochastic reconfiguration on symmetry-tied tables and can be stopped and resumed. `transfer.py` carries a trained state to another cell or stripe period. `entry/make.py` writes a stand-alone package that the official verifier can load.

**How to use it:** `build.sh`, then `test_pbf.py`, then `ptrain.py --init state.npz --out run`. Needs NumPy, SciPy and g++ only.

**Limits:** CPU only. On 8x48 with 352 electrons it gives about 75 samples with energies per second on 4 cores. Starting orbitals and pair factors come from the published 6x48 states (alkaplan/qmbl-hubbard-6x48, Apache-2.0, built on VarBench).

**To reach another cell, use `joint.py`, not `transfer.py`:** on branch `claude-joint-size-fit-20261224`, commit dd55c6b6, it defines every number on a reference lattice, `jfit.py` fits them on any list of cells and `jmeasure.py` carries a fit to any torus whose length is a multiple of 16. Fit on 6x16 at the target's hole density: a second size adds nothing ([log](../../log/2026-12-24-X-hubbard-joint-size-fit-CLAUDE.md)).

**Changes:** 2026-12-24, Claude: added the pointer to `joint.py`.
