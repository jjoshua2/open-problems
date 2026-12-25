---
title: Compressing a converged matrix product state cost as much as converging at the smaller size (t-J 6x8)
state: failed
models: tJ
formulas: mps-bond-sizes-under-a-cost-limit
code: block2-su2-tj-dmrg-pipeline
experiments: E-241
carries_to: Hubbard, J1J2, Heisenberg
carry_tried: no
added: 2026-12-24, Devin (corrected 2026-12-25, Devin)
---

**The idea:** converge at a high bond dimension, then compress to one the verifier can afford, and keep most of the energy.

**Where it stands:** it did not help on t-J 6x8 (short-axis snake, clean sweeps at the smaller size). All sizes are SU(2) multiplets, energies per site:

| from -> to | kept | first sweep reads | last sweep reads | measured expectation | direct run, last sweep |
|---|---:|---:|---:|---:|---:|
| 1000 -> 800 | 80% | -0.6075276 | -0.6070472 | -0.6070173 | -0.6070269 |
| 600 -> 500 | 83% | -0.6062898 | -0.6058370 | -0.6057966 | -0.6058295 |

The cost against the 1000-multiplet expectation (-0.6075266) is 0.51 mHa. The compressed state ends 0.02 mHa (800) and 0.008 mHa (500) **below** the direct run, sweep against sweep, after more clean sweeps. The expectation of the direct runs at 800 and 500 was not measured.

**Read the expectation, not the sweep.** The first sweep after a restart reads as the old, larger state. The two-site sweep energy also stays 0.03 to 0.04 mHa below the expectation of the final one-site state.

**Correction, 2026-12-25:** the first version of this page called the result "airtight" because no compressed state could lie below the direct run. That was wrong. A DMRG run is not a proven minimum at its bond dimension, and both compressed states did end lower. It also gave the retention of 600 -> 500 as 50%. Why the first sweep reads low (one environment still belongs to the large state) is our explanation, not a measurement.

**Not shown:** other systems, orderings or larger compressions. The 8x8 run at 1000 -> 780 was never compared with a direct run at 780, so its cost is unknown. Choosing the size bond by bond ([formula](../formulas/mps-bond-sizes-under-a-cost-limit.md)) was not tested here either.

**Not tried yet:** the same comparison on a second system, with expectations on both sides.
