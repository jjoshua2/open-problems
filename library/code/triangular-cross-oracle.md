---
title: Independent CPU point checks of a polarized triangular fluid and projected crystal
kind: verifier
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/oracle_motion.py
licence: Apache-2.0
models: HEG2D
formulas: local-energy-kinetic-estimators, signed-kinetic-controls, bounded-translation-anchors, paired-projection-normalization
tests: Both 128/31 twists of the fluid and crystal passed local PyTorch AD, Ewald and signed symmetry checks. Both crystal shift laws replayed.
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

**What it does**

[oracle_motion.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/oracle_motion.py#L31-L157) on `codex/heg-cross-motion` extends [grid/oracle.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/grid/oracle.py) to the 64- and 128-electron polarized triangular families at $r_s=30$–33. The fluid uses real occupied plane waves and a capped scalar gate. The crystal uses a distinct uncapped gate and localized Gaussian orbitals, with twist signs from integer image parity. The [full diagonal AD trace](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/oracle_motion.md) includes backflow. Native values supply the comparison. A second Ewald splitting checks the potential.

**How to use it**

From `research/heg-periodic-fields` with the day kernels, NumPy, SciPy, CPU PyTorch, the X0 models, measurement banks and bounded shifts available, run

~~~bash
source motion/env.sh
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
nice -n 18 python3 motion/oracle_motion.py mxG128r31X010 mxG128r31X011
nice -n 18 python3 motion/oracle_motion.py mxC128r31X010 mxC128r31X011 --bounded
~~~

Provide measurement keys for final 10 and 11. The [replay](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/oracle_motion.py#L160-L263) regenerates the full Philox draw order to recover one selected anchor and translation. Keep the conventional weight's shift-independent normalization when checking a row, even though it cancels from an energy ratio. See [paired normalization](../formulas/paired-projection-normalization.md).

**Limits**

The [fluid](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/oracle_mxG128r31X010_mxG128r31X011.json) and [crystal](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/oracle_mxC128r31X010_mxC128r31X011.json) checks used the middle retained time of zero-based chain 3 at each twist. Maximum energy discrepancies were below $5\times10^{-9}$ and $8\times10^{-9}$ µHa/e respectively. Absolute kinetic errors stayed below $1.6\times10^{-11}$ µHa/e. The crystal weight discrepancy divided by the larger of one and the absolute stored weight stayed below $7\times10^{-13}$. This checks selected rows and signed symmetries. It supplies no independent ensemble energy, rare-tail guarantee or mixing evidence.

For a complementary statistical check, [the sector replay](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/cmcheck.py) tested the zero-momentum projection on the [crystal guide](cross-crystal-guide.md) banks. It uses native scores, while the point checks on this page use independent automatic differentiation. Both checks leave the [rare-event sampling question](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/kinetic-results.md) open.

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).
