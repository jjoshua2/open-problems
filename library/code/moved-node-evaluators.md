---
title: Standalone states for 14 electrons in 3D and 26 in 2D, with moved nodes and a capped field
kind: wavefunction
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/nodes/state.py
licence: Apache-2.0
models: HEG3D, HEG2D
formulas: moved-node-backflow-and-pairing, periodic-distance-and-gaussian-field, bounded-log-gates, density-triangles
tests: wrap, translation, exchange sign and spin swap to 1e-13 (Claude 2026-12-23, three packaged states); JAX against native derivatives for the modes version (modes/data/jax14_30.json)
experiments: V-098, V-097, V-099, V-084, V-085, V-083, V-096, E-110, E-113
added: 2026-12-23, Claude
---

**What it does:** complete wavefunctions in one file each, NumPy for a single configuration and JAX for a batch through `build(instance)`. They differ in what they contain:

| File | Contains |
|---|---|
| [unified/state.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/unified/state.py) | capped field with 12 charge and 12 spin shells, original nodes, 14 electrons |
| [nodes/state.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/nodes/state.py) | the same plus multi-width backflow and three pairing shells, 14 and 26 electrons |
| [modes/state.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/modes/state.py) | the same plus charge and spin wave displacement and dressed orbitals |
| [cycles/grok.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/cycles/grok.py) | modes version plus higher shells and density triangles (written by Grok, Apache-2.0) |

**How to use it:** float64, positions in **bohr**, spin up first, `dict(np.load(weights))` as parameters. Each weight file replaces the whole older stack. Never add two of them.

**Limits:** listed closed-shell cells and densities only. The triangle version labels its groups as cubic orbits, which is not quite right, see [density-triangles](../formulas/density-triangles.md). All these states failed the strict uniform compression screen.
