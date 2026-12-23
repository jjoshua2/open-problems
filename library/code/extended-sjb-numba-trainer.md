---
title: CPU trainer for the 49-parameter 2D state, with checkpoint transfer
kind: optimizer
origin: ours
author: Grok Bot, on the state by patunz and ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/tree/1d810b22e480b9a8439897133b33572df4f39a21/qmbl-heg2d-sjb
licence: Apache-2.0
models: HEG2D
formulas: sjb-base-state, plane-wave-jastrow-conventions, stochastic-reconfiguration-step
tests: log amplitude equal to the JAX state to 1e-10 on every instance, official logpsi-check passes (README and official_logpsi.log); numba energies agree with two-seed verifier runs on three cells (README table)
experiments: V-023, E-091, F-056, F-095, V-051
added: 2026-12-23, Claude
---

**What it does:** variational Monte Carlo and stochastic reconfiguration in numba, for any closed shell and spin polarization in 2D, no GPU.

| File | Use |
|---|---|
| [heg2d_sjb.py](https://github.com/jjoshua2/open-problems/blob/1d810b22e480b9a8439897133b33572df4f39a21/qmbl-heg2d-sjb/heg2d_sjb.py) | value, analytic kinetic energy, Ewald energy |
| [sjb_vmc.py](https://github.com/jjoshua2/open-problems/blob/1d810b22e480b9a8439897133b33572df4f39a21/qmbl-heg2d-sjb/sjb_vmc.py) | `train`, `average` checkpoints, `measure` |
| [transfer.py](https://github.com/jjoshua2/open-problems/blob/1d810b22e480b9a8439897133b33572df4f39a21/qmbl-heg2d-sjb/transfer.py) | move a checkpoint to another cell size, contact slope kept exact |
| [to_ext.py](https://github.com/jjoshua2/open-problems/blob/1d810b22e480b9a8439897133b33572df4f39a21/qmbl-heg2d-sjb/to_ext.py) | convert to the JAX state and check it |

**How to use it:** set `HEG_INSTANCE` to an instance file, then `python sjb_vmc.py train --init init.npz --out s1`. The README has the two-stage settings that worked for 21, 37 and 42 electrons, in the order rough then fine.

**Limits:** the state here has the **uncapped** displacement term. Its large-cell and dense states failed the compression test and were withdrawn (F-056, F-095). Export through the [capped adapter](capped-sjb-adapter-with-layers.md) instead. `transfer.py` rescales radial shapes with the cell and not with $r_s$, and multiplies nothing for the change of density unless you pass its last argument.
