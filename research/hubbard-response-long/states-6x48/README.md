# States for the 6x48 cells, handed to the joint-size thread on 2026-12-24

All U = 8, no t'. Energies per site from our own sampling; the held-out numbers come from chains the fit did not see.

| file | what | energy |
|---|---|---|
| `t132_c0.npz` | live #221 (132+132) with its small count table moved into the pair table | -0.67981(10), 8,192 samples (live -0.680006(55)) |
| `t120_c0.npz` | live #222 (120+120, stripe period 6), same | -0.8261 (live -0.826060(65)) |
| `g132.npz` | with a response fitted on 8,192 samples, 198 numbers | held out -0.0020(1) |
| `g120.npz` | the same | held out -0.0023(1) |
| `s44.npz` | 6x16, 44+44, carried from `t132_c0` by `transfer.py`, not trained | -0.68025 |
| `g44.npz` | with a fitted response | held out -0.0023(3) |
| `j44_avg.npz` | trained together with the response, 36 steps | -0.68387(14), level since step 15 |

What we saw:

- Tables, orbitals and response of `j44_avg` carried to 6x48 with `transfer.py` (response times one number): -0.6818(4), and -0.6820(3) with an own fit added. Not trained there yet.
- The orbital change matters: `j44_avg` with the orbitals of `s44` has only -0.68209(16).
- `jtrain.py --lr 0.15` blows up on 6x16; 0.06 is stable.
- Use `pos=True` (792 numbers) only with a strong regulariser on 6x48: with 8,192 samples it overfits on 120+120.
- Period 6 (120+120) was never tried on a small cell. 6x12 with 30+30 or 6x24 with 60+60 has the same filling.
- Single precision goes wrong near zeros of the determinant, where the response keeps the weight finite. `fast.py` runs chains in double and checks outlying energies in double.
- The features behind the fits are in the project's shared folder, `hubbard-response-6x48/` (`ffeats.py` output).
