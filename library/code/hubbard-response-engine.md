---
title: Two-body response on propagator-backflow states, with fast ratios and a host state for the verifier
kind: wavefunction
origin: ours
author: Claude
link: https://github.com/jjoshua2/open-problems/tree/cb3a6b4658e23c68fb13bed3af08b774bdace076/research/hubbard-response
licence: Apache-2.0
models: Hubbard
formulas: two-body-response-on-determinant, propagator-backflow-in-plane-stripe
tests: tloc.py, tfast.py, tjoint.py, tresp.py, entry/test_entry.py, pr118/test_jax.py, all described in the folder
experiments: N-04
added: 2026-12-23, Claude
---

**What it does:** adds a two-body response to a state of the [propagator engine](hubbard-propagator-engine.md), fits it on held-out samples, trains both parts together and writes a stand-alone package for the official verifier. `pr118/` holds upstream PR #118's state (scidis, MIT) in C++ and the script that takes it apart.

**How to use it:** put `pbf.*`, `hubbf.*`, `mf.py`, `start.py` from `research/hubbard-backflow` next to the files, then `b.sh`; `feats_loc.py` or `ffeats.py`, `lfit.py`, `lmake.py`, `init.py`, `jtrain.py`, `entry/make.py`.

**Limits:** CPU, one smoothing time, one determinant over both spins. About 160 samples with energies per second on 4 cores for 6x16.
