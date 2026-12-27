---
title: Evaluate a signed crystal at a Bragg phase origin and sample it from pinned draws
kind: wavefunction
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/transl91.py
licence: Apache-2.0
models: HEG2D
formulas: bragg-origin-stencil, auxiliary-translation-weights, pair-cusp-with-backflow, translation-projected-energy
tests: Native fixed-point branch, wrap, permutation, common shift and kinetic step checks on 91/40 C. A close-pair scan retained the inherited cusp defect. Independent JAX parity was measured only for pinned A.
experiments:
experiment_log: X-heg91-gamma
added: 2026-12-27, Codex
---

**What it does.** [transl91.py](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/transl91.py) on `codex/heg-cross-motion` builds a [translation-invariant amplitude](../formulas/bragg-origin-stencil.md) using one signed determinant value or a signed sum at seven offsets. The native evaluator differentiates the moving origin. The measurement uses [auxiliary translations](../formulas/auxiliary-translation-weights.md) to reuse the pinned bank. See [derivation and interfaces](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/transl91.md).

**How to use it.** With a [pinned bank](gamma-crystal-translations.md) and its matching model, run from the HEG research root

```bash
source gamma91/env.sh
research_cpu gamma91/transl91.py BANK --per 96 --width .068 --seed 60000201 \
  --extra 4 --rings 0 1 --test --haar
```

The [single-point interface](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/transl91.py#L47-L69) accepts scaled Cartesian positions of shape (91,2), primitive rows, a callback returning sign and log magnitude, and NumPy or JAX NumPy. Divide bohr coordinates by 40. The native batch equivalent is `native(s,x,mode,rings,width)`, with mode 2 for kinetic and potential evaluation. Specify width explicitly to match the callable trial. The CLI otherwise derives the width from the model.

**Limits.** On the [shared C subset](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/data/translg91testCr01p96a4s60000201w0.068H.json#L516-L556), seven points improved over one by 2.022 ± .441 µHa/e with a lag-based error of .550. The difference from continuous projection was unresolved. Both rules gave about −.01330 residual scaled slope on one close pair. Neither has a fresh direct energy confirmation. The [JAX audit](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/data/parityA.json) covered the earlier pinned A model only. The native implementation approximates two Hessian actions by centered differences and rejects singular stencil endpoints.

[Experiment X-heg91-gamma](../../log/2026-12-27-X-heg91-gamma-Codex.md).
