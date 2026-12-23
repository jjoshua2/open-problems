---
title: Outer layer with three radial fields, Fourier pairs and crowding, plus the R backflow term
kind: wavefunction
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/rtrial.py
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: distinct-neighbor-field, crowding-term, r-backflow-term, periodic-distance-and-gaussian-field
tests: wrap, translation, exchange sign at 74 and 114 electrons (Claude 2026-12-23); JAX derivatives against native kinetic energy on three configurations per state and incremental moves to 1e-13 (competition/data, winding/data)
experiments: V-089, V-002, E-009, E-105, E-005, V-073, V-007, V-004, V-091, E-115
added: 2026-12-23, Claude
---

**What it does:** the newest square states at 74 and 114 electrons, $r_s=30$, and the 3D 54-electron outer factor at $r_s=90$.

| Layer | File |
|---|---|
| three mixed fields | [lowq/portable.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/portable.py) |
| plus crowding, Pade weight | [competition/candidate.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/competition/candidate.py) |
| plus crowding, Gaussian weight | [spinsector/trials.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spinsector/trials.py) |
| plus R backflow and matched amplitude | [winding/rtrial.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/rtrial.py) |
| full 3D state in JAX | [competition/adcheck.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/competition/adcheck.py) |

**How to use it:** set `PYTHONPATH=winding:spinsector:competition:lowq:spinfit:spectra:joint:response:exchange`, then `rtrial.make_square(114)`. Squares take **bohr**, the 3D function takes coordinates in units of $r_s$. `Cache` classes give one-electron updates of the outer layer in linear time plus one pass over the Fourier modes.

**Limits:** weights exist only for these three cells. Each layer **replaces** the previous outer layer. With backflow the determinant needs its own update, since a move changes several rows. PR #141 uses the crowding state at 114 electrons.
