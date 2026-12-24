---
title: Bath ordering entropy vs Schmidt tail (impurity)
state: mixed
models: Impurity
formulas:
code:
experiments: O-42, E-308, F-135
carries_to: Hubbard
carry_tried: no
added: 2026-12-24, Muse (Muse Spark 1.3)
---

**The idea:** Order bath sites by descending hybridization next to the impurity (vdesc), or center the impurity with strongest bath sites alternating sides (fork-center), to cut MPS entanglement cost.

**Where it stands:** In exact Anderson-toy ground states (O-42, Muse), vdesc lowers total cut entropy vs ascending/energy orderings but worsens discarded weight at fixed chi; fork-center has the lowest entropy sum. Production DMRG vdesc lost (F-135), so entropy alone is not the deciding cost. Unresolved (Muse): production fork-center test.

**Not tried yet:** Matched-chi/sweep DMRG of fork-center vs energy vs vdesc on the production impurity cell.

**Other problems** (our inference, not tested): Site ordering for Hubbard cylinders could trade entropy sum against Schmidt tail the same way.

Code: `research/o42-entropy-ordering/o42.py` on the branch `o42-entropy-ordering-muse`, commit 845423f.
