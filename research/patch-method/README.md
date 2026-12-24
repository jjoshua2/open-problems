# Exact energies of magnets from small open patches

Test of a linked-cluster expansion in rectangles as a source of target energies. The recipe was committed before the runs ([RECIPE.md](RECIPE.md), commit eebb0dd). Energies are per site, S.S units, for the infinite lattice. CPU only, patches up to 8x8, about 3.5 core hours.

| Magnet | Patch forecast | Reference | Miss |
|---|---:|---:|---:|
| Square, J2 = 0 | -0.66942 ± 0.00093 | -0.669437, exact | 0.00002 |
| Square, J2 = 0.2 | -0.59096 ± 0.00071 | -0.59135, our 10x10 target moved to infinite size | 0.0004 |
| Square, J2 = 0.5 | -0.49638 ± 0.00025 | -0.4966, our 16x16 and 20x20 targets moved to infinite size | 0.0002 to 0.0003 |
| Shastry-Sutherland, J = 0.7 | -0.38817 ± 0.00061 | at or below -0.3881, best published tensor network state (arXiv:1212.2983) | none known; we had no target |

**By the rule fixed in advance the method passes. In substance it doesn't beat our targets on the ordered magnets.**
- The hit at J2 = 0 is partly luck. The same recipe stopped at 6x6 misses by 0.0012, and it leans on an extrapolation that moves the 8x8 value by 0.0018.
- At J2 = 0.2 and 0.5 it lies above our targets by 0.0002 to 0.0004, as much as a usual target error (about 0.0002). At J2 = 0.5 the best 20x20 state (-0.4967987, or about -0.4966 at infinite size) already points below it.
- It is worth using on magnets with a gap. For Shastry-Sutherland at J = 0.7 the plain values settle by themselves: -0.38529, -0.38762, -0.38817 for patches up to 4, 6 and 8. If the steps keep shrinking by the same factor, the limit is near -0.3883 (worked out after the runs).

**What it gives:** a first target for Shastry-Sutherland at J = 0.7, -0.3882(6), for 12x12 and 16x16. This assumes that size effects of the periodic cells are small there; the exact 6x6 cell has -0.38858. Room: 1.2% below the listed 12x12 value (-0.38359), 0.5% below our 16x16 state (-0.38608).

**Checks.** DMRG agrees with exact diagonalization on four patches (to 2e-8), with the exact 6x6 energy to 1e-5 in total, and with the simulation value of the 8x8 patch at J2 = 0 (-39.618376) to 3e-5 in total. The J2 = 0 reference was known to me before the runs; so were rough values at J2 = 0.5.

**Limits.** Energies of the largest patches must be good to about 1e-3 in total, since the error is divided by 4 only. 10x10 patches would need several thousand multiplets. The references at J2 = 0.2 and 0.5 are our own targets, not exact values.

## Files
- `patches.py`: one patch by spin-symmetric DMRG. `jobs.sh`: all of them, four at a time (about 65 minutes on 4 cores). `check.py`: against exact diagonalization.
- `patches.jsonl`: every patch energy. `combine.py`: the forecasts, output in `forecasts.txt`.
- Needs `pip install block2 scipy`.
