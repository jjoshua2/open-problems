---
title: Exact spin sector, local trial and phonon integral checks
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/tree/1a14789a6a699241f84957367ecb408f0323f290/research/bipartite-cuts
licence: none found
models: Heisenberg, TFIsing, HEG2D
formulas: bipartite-fields-and-transfers, clipped-matrix-phonon-trace
tests: Full spin masks and direct Pauli checks, two block contractions, literal geometry and separate dyadic spectral integral replay
experiments:
added: 2027-01-01, Codex
---

[Spin, Ising and phonon evidence](https://github.com/jjoshua2/open-problems/tree/cc3cd8757740b77642c9ea045df1e0c1ee450a2e/research/spin-phonon). Run the chain replay with Python, C++17 and GMP. The [Ising script](../../research/ising-rotations/verify.py) takes an index checkout with the archived product inputs. Use the archived integers without refitting. [Bipartite replay](../../research/bipartite-cuts/replay.sh) tests all additional bounds using a pre-transfer CSV and the original geometry pin. [Integral](../../research/spin-phonon/phonons/enclose.py) takes grid size 1024. Its result is conditional on the positive symbol and requires the analytical theorem to apply to the many-body problem.
