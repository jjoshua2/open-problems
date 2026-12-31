# 27 electrons in bcc: which 8 of the 24 waves

First test of C-07 in [MISSED.md](../../MISSED.md). One determinant of 27 plane waves times a pair function, all spins alike, bcc cell, periodic. The two choices of the open shell have the same pair function form, optimized for each.

- **best**: the largest exchange energy among swaps from 40 random starts. Total momentum (-6, -3, -11) in this program's axes, a symmetry copy of the [certified best](../certified-heg3d-bcc27-momentum-star/README.md).
- **lex**: the first eight waves of the shell in this program's ordering. Total momentum (0, -6, -12).

## Result (own sampling, µHa per electron)

| rs | best | lex | best minus lex | exchange alone | best minus listed |
|---|---|---|---|---|---|
| 1 | 1262380 ± 87 | 1262654 ± 87 | -274 ± 123 | -616 | +833 |
| 1, first pair function | 1262357 ± 87 | 1262682 ± 85 | -324 ± 122 | -616 | +810 |
| 10 | -49979.8 ± 6.7 | -49998.8 ± 6.6 | +19.0 ± 9.5 | -61.5 | +340 |
| 1, best with a small backflow | 1261776 ± 53 | not run | | | +229 |

Both rs 1 comparisons together: -299 ± 87, so the choice matters there, about half of what exchange alone says. At rs 10 correlation removes the advantage, and exchange is no guide.

**No state here is below the listed values**, 1.261547(1) Ha at rs 1 and -0.050320(5) at rs 10. A pair function alone can't pass the gate. A crude backflow with six numbers closes about three quarters of the gap at rs 1.

## Files

- `fill.py RS best|lex|sym OUT STEPS SAMPLES [bf]`: the state, its optimizer and the sampling. Energies use the verifier's own `local_energy_parts_fn` (v1.14.3), so a determinant with complex waves needs nothing new there. Forward and reverse Laplacians agree to 1e-13 Ha on 32 rows. It expects the verifier in `/home/claude/ext-verifier`.
- `hf_control.py`, `hf_direct2.py`, `hf_walk.py`: the bare determinant against its exact energy, by the random walk, by exact independent samples, and by the walk with the structure factor as control variate. `runs/controls.txt` has every run.
- `q2.sh`: the four runs in the table. `runs/`: results and step logs.
- `runs/first/`: the first round. Its rs 10 runs are **failures of the start, not results**: the starting pair function pulled the electrons into a clump (energy +0.95 Ha), and the optimizer never got out. `fill.py` starts from the plasmon value at contact instead.
