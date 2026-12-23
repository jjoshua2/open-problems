---
title: Holstein chains in a generated phonon basis
kind: analysis
origin: ours
author: Grok Bot
link: https://github.com/jjoshua2/open-problems/blob/d81560ff01268602cc0a7cf8e934af3a05b85e28/qmbl-holstein-polaron/holstein1.py
licence: Apache-2.0
models: Holstein
formulas: holstein-polaron-convention
tests: 4 sites w 0.5 g 1 and the zero-hopping limit rerun by Claude 2026-12-23; comparisons with published values in the folder's README
experiments: E-140
added: 2026-12-23, Claude
---

**What it does:** `holstein1.py` solves one electron on a ring from states grown by applying H repeatedly. [holstein_e.py](https://github.com/jjoshua2/open-problems/blob/d81560ff01268602cc0a7cf8e934af3a05b85e28/qmbl-holstein-polaron/holstein_e.py) takes several electrons with a cap on the total phonon number, and a Hubbard U.

**How to use it:** `python holstein1.py --N 30 --w 0.5 --g 0.574456264654 --gen 20`. Raise `--gen` until the energy stops moving. At strong coupling limit the cloud with `--R 4`.

**Limits:** the official verifier has no boson models, so these energies can't be entries (O-41).
