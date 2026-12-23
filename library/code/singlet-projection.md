---
title: Total-spin-zero projection by angular quadrature, with checks
kind: analysis
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/double.py
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: singlet-projection-energy, spin-angle-and-stiffness, translation-projected-energy
tests: formulas reproduced by an independent program for 4, 6 and 8 spins to 3e-10 (Claude 2026-12-23); eight-spin brute force and matchings up to ten spins in spinsector/data and winding/data
experiments: V-001, E-001, E-148, E-146, E-147, V-072, F-109
added: 2026-12-23, Claude
---

**What it does:** given spin angles $\theta$ and their Jacobian $J$ for a batch, `spin(x, q, theta, J, exact)` returns norm, squared derivative, spin peak at $q$ and at 0, and the gradient of the log norm. `score` combines that with a polarized parent, a translation projection and a change of density.

- quadrature nodes [spinsector/singlet.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spinsector/singlet.py#L6-L16)
- short version without translation [spinsector/deep.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spinsector/deep.py#L4-L22)
- angle that follows the lattice [winding/lock.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/lock.py) and [winding/jointlock.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/jointlock.py)
- cheap training estimate [winding/axis.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/axis.py)
- independent checks [spinsector/brute.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spinsector/brute.py) and [winding/matching.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/matching.py)

**How to use it:** `exact=True` is right for any angles and costs about $N^2/8$ nodes. The default 192-node rule is only for long-wave angles: compare the two on a few configurations first, as `run` does. `S_s(0)` must come out as zero.

**Limits:** even $N$, divisible by four for the node counts used. The cost per configuration grows as nodes times $N^2$. It keeps every zero of the polarized parent.
