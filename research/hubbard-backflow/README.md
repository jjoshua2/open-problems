# Hubbard backflow engine (CPU)

Work for Q-10 and Q-12 of the [research index](https://github.com/jjoshua2/open-problems/tree/research-index). `hubbf.cpp` samples, measures and differentiates Hubbard states with one particle-hole determinant, pair factors and neighbour backflow; `hubbf.py` wraps it.

- `build.sh`: builds against the OpenBLAS inside NumPy.
- `test_exact.py`: every 4x4 configuration against NetKet's Hamiltonian and an independent determinant.
- `check_6x48.py`: reproduces the published 6x48 states.
- `fit6.py`, `mf.py`, `start.py`: mean-field stripe orbitals fitted to the published 6x48 state, carried to other tori.
- `quick.py`: short energy of a starting state.

The wave-function form, the starting pair factors and the backflow coefficients come from VarBench (github.com/varbench/methods, Apache-2.0) through github.com/alkaplan/qmbl-hubbard-6x48 (Apache-2.0, Devin for Alex Kaplan).

## Conditioned propagator backflow (Q-11, Q-12)

psi = J det[P_x B(x) E(x) Phi], one determinant with the moments in the plane. `cbf.cpp` / `cbf.py` is the engine, `tbf.*` the published onsite form (Liu and Zhang, arXiv:2612.11302).
Tables are shared by all sites, so they carry over to other cells.

- Build with `./build.sh`, then `python3 test_cbf.py full`.
- `ttrain.py --kind cbf --init X.npz --out runs/Y --nel N`: resumable training. `tmeasure.py X.npz chains samples thin burn seed`: energy from random starts.
- `cbf_transfer.py in out ly`: longer cell at the same width, any multiple of the spin period 16. **Changing the width fails** (the `b` table has a different slot count on wider cells); use `meanfield.py in out lx ly [nel]`, which refits the one-body Hamiltonian.
- `cscreen.py`: share of the local-energy variance that new terms explain. `ablate.sh steps`: trains 6x16 with one block frozen at a time (written, never run).
- `entry/`: log psi for the official verifier, and the three submitted checkpoints.
- The engine has no diagonal hop t' yet.

States in `states/` (energies per site at U = 8, 1/8 holes, our own sampling, raw lines in `measurements.txt`):

| file | cell | energy |
|---|---|---|
| `a16_onsite.npz` | 6x16, published form | -0.751676 ± 0.000054 |
| `a16_ext.npz` | 6x16, all terms | about -0.7548 in training, not measured separately |
| `b32_all.npz` | 6x32, trained | -0.754454 ± 0.000050, three runs pooled |
| `entry/6x48`, `entry/6x64` | carried over from 6x32, untrained | -0.754349 ± 0.000087, -0.754192 ± 0.000073 |
| `w16x32.npz` | 16x32, orbitals fitted roughly, untrained | -0.749601 ± 0.000475 (320 samples; listed -0.7507) |

`h_par.pkl` holds the fitted one-body parameters behind `w16x32.npz`.

## Other couplings (X-hubbard-terms-and-coupling)

`cbf.State` takes a diagonal hop `t2` that enters H as `-t2`, like the verifier's. `job.sh` trains and measures one state, `ablate.sh` and `drop.py` switch terms off, `rule.py` compares or interpolates two states,
`stripes.py` changes the stripe period, `tcells.sh` makes the 6x48 cells at U = 12 with a diagonal hop from the 6x16 states `U12`, `T+25` and `T-25` in `states/coupling/`.
All raw lines are in `states/coupling/measurements.txt`; the packages for the verifier are in `entry/u12/`.

**Which terms carry the gain** (6x16, U = 8, 1/8 holes; every line trained for 120 steps with `--lr 2 --lr_end 0.5`, then measured from random starts, 102,400 samples). "Field" is the dependence of `f0` and `ja` on the four neighbours; "mixing" is `fm`.

| terms switched on | energy per site | share of the gain |
|---|---:|---:|
| none (the published onsite form, same training) | -0.751850(82) | 0 |
| field | -0.753946(74) | 61% |
| field, mixing by the site's own state only (4 numbers) | -0.754688(63) | 83% |
| field, mixing | -0.755047(66) | 93% |
| field, mixing, outer kernel (no `hop`) | -0.755039(61) | 93% |
| field, mixing, inner hop (no `kap`) | -0.755262(63) | 100% |
| mixing, inner hop, outer kernel (no field) | -0.754468(66) | 76% |
| field, inner hop, outer kernel (no mixing) | -0.754253(67) | 70% |
| all | -0.755274(62) | 100% |

`kap` adds nothing and `hop` 0.0002. The 4-number mixing is close to one number: -0.68 when the other spin alone sits on the site, -0.20 when both do, about 0 otherwise.
So an electron's spin is turned mostly where it meets a single electron of the other spin. The states are `states/coupling/pass2_*.npz`; the older `lo_*` files come from a shorter training that had not converged and overstate the mixing.

**A rule for U.** Move every table and pair factor along one straight line in U through the states trained at U = 8 and U = 16: `rule.py --mix states/coupling/pass2_none.npz states/coupling/U16.npz w out.npz U 0` with w = (U - 8) / 8. Same cell, no training at the other U:

| U | nearest trained state unchanged | rule | trained there | recovered |
|---:|---:|---:|---:|---:|
| 6 (outside) | -0.8410(13), from 8 | -0.86067(31) | -0.861233(49) | 97% |
| 12 | -0.5835(25), from 8 | -0.632265(71) | -0.632425(77) | 99.7% |
| 20 (outside) | -0.5150(15), from 16 | -0.52302(41) | -0.524781(79) | 82% |

The same line drawn in 1/U is worse at all three. The terms must move together: scaling one term, or taking a few of them from the state at the other U, recovers less or makes things worse (`states/coupling/swap.txt`, `swap.py`). The orbitals need not change.

**12x12 with 1/6 holes (60+60 electrons): no record.** Start from the 6x12 state with stripe period 6, widened, tables set by the rule, then trained on the cell (80 and 70 steps, `--lr 3 --lr_end 1 --shift 0.01 --nel 120`).

| U | widened, by the rule | trained | listed |
|---:|---:|---:|---:|
| 6 | -0.91208(43) | not trained | -0.92516 |
| 10 | -0.75271(54) | -0.75983(15) | -0.76179 |
| 15 | -0.6352(15) | -0.66382(17) | -0.66690 |

The listed values are from a paired neural state (HFPS). Ours has no pairing term. The start is much worse than on 6x16, so the change of width and the tables at 1/6 holes need training even where the rule in U holds.
**16x16 at U = 8 with a diagonal hop, 1/8 holes** (claim X-hubbard-16x16-tprime). Own sampling, energies per site:

| state | t' = -0.1 | t' = -0.3 |
|---|---:|---:|
| listed | -0.73700 | -0.73752 |
| untrained: stripes 8 apart, one hole per site | -0.7407(8) | -0.7274(9) |
| untrained: stripes 4 apart, half a hole per site | -0.7371(9) | -0.7346(8) |
| untrained: no stripes | -0.7305(8) | -0.7346(7) |
| best order, trained | -0.74136(19) | -0.73701(26) |
| with d-wave pairs (`pstart.py`, `pairtrain.py`) | no gain | -0.74005 |
| with the two-body response | -0.7442(4) | -0.7441(10) |

So the best order changes from filled stripes without pairs to half-filled stripes with d-wave pairs, and pairs gain about 0.004 there. Without stripes they gain nothing.
`screen.py` compares the untrained orders. The packages with the response are in `../hubbard-wide-response/16x16_t12_-0.1` and `../hubbard-paired-response/16x16_t12_-0.3`.
On 16x16 some occupied levels sit on the nodes of the d-wave field, where the pair amplitude is infinite: `pstart.py` caps it, and `ppf.cpp` recomputes in the basis of the pairs so that no digits are lost.

Later training by another thread took the 12x12 state at U = 10 to the listed value, see the correction in `log/2026-12-24-X-hubbard-12x12-sixth-holes-CLAUDE.md` on `research-index`.

Charge and spin order, pairing and short formulas for the tables: [ORDER.md](ORDER.md), with forecasts in [FORECASTS.md](FORECASTS.md). [PAIRING.md](PAIRING.md): the same states with a d-wave pairing term.
