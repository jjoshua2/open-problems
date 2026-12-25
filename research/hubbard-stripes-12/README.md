# 8x48 with stripes 12 apart

U = 8, no t', 176+176 electrons (1/12 holes), periodic. Energies per site, own sampling. The code is `research/hubbard-response-carried` of branch `claude-joint-size-fit-20261224` (81daa5c), unchanged, run with `--lam 12`. Copy these files into it.

**Why:** with stripes 8 apart the starting orbitals of 8x48 are an open shell: eight levels at the Fermi level hold four electrons. With stripes 12 apart the four walls are exactly filled and there is a gap of 0.19 t.

| state | stripes 8 apart | stripes 12 apart |
|---|---|---|
| gap of the starting orbitals, 8x48 | 0 | 0.192 |
| determinant trained on the small cell (6x16, 6x24) | -0.6803 | -0.6789(2) |
| the same with the response | -0.6841 | -0.6823(1) |
| determinant on 6x48 | -0.68036(5) | -0.67875(20), carried |
| determinant on 8x48 | -0.67864(2), trained there | -0.67812(20), carried |
| with the response on 8x48, carried | -0.68027(12) | -0.6805(3) |
| with the response on 8x48, 12 training steps there | -0.6807 | -0.680790(82), fresh starts |
| trained to the end | -0.681030(15), #220, 48 steps | -0.681100(86), 28 steps, fresh starts |

**The two spacings end at the same energy.** Nothing here to enter.

- `facm.py`: energy of a carried state for several factors on its response. The constant c0 has to be refitted on the larger cell, because the sum of the response grows with the cell. With the small cell's c0 the energy was 0.003 too high.
- `gap.py`, `gap2.py`: levels around the Fermi level for each cell and spacing.
- `q12.sh` to `q15.sh`: the exact commands. `runs/`: states and logs.
