---
title: Large matrix product state of a Hubbard cylinder as a sampled amplitude function, with an exact local-energy kernel
kind: tensor network
origin: ours
author: Claude
link: https://github.com/jjoshua2/qmbl-artifacts (folder hubbard-cylinder-mps, commit 6216124a289f2a749ccc79371089b270a1afb768; goes public with the entries)
licence: Apache-2.0
models: Hubbard
formulas: mps-energy-and-truncation-error
tests: verifier operator on 4x4 (3e-14); logpsi-check against a separate numpy contraction on all five states (2e-13); kernel against the verifier's sum over connected configurations (7e-13)
experiments: X-hubbard-strips-sampled
added: 2026-12-25, Claude
---

**What it does:** runs spin-symmetric DMRG with block2 and hands the state to the verifier as a flax function that is sampled, not contracted. The verifier's exact contraction stops near 1,200 multiplets on 64 sites. Sampling took states of 2,000 and 2,500 multiplets, and five 4x16 rows went below their listed DMRG values.

**How to use it:** `build/dmrg_hub.py` (saves every round, resumes), `build/export_hub.py`, `build/pack_hub2.py`, then score with `--kernel hub_mps2.py:make_kernel`. `checks/score_hub.py` runs the verifier with a C++ copy of the state: 1 to 1.8 hours per full run on 4 cores.

**Limits:**

- Any width up to the cost of DMRG, open along the chain, t' = 0, total spin 0.
- The flax version needs a GPU: 13 to 23 ms per amplitude and 0.7 to 1.0 s per local energy on one core. Not timed on a GPU yet.
- At U = 2 check the band filling with `build/bands.py`. DMRG can stay in a wrong one and look converged. `PIN=0.6` starts it in the right one.
- Never run a second block2 program on the scratch folder of a running solve.
