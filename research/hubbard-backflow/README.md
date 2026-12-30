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

## Response on wider cells at U = 8 (X-hubbard-14x16-joint)

- `rwiden.py wide0 small0 small1 out`: gives a wider cell (`widen.py`) what training with the response did on a narrow one.
- `ronenum.py state features out`: fits one multiple of a carried response and **resets its constant**. Always run it after `rwiden.py`, `rgrow.py` or `rcarry.py`: they assume that the bracket has mean one, which is no longer true after joint training.
- `states/u8_6x16_response.npz` (6x16, -0.75950 ± 0.00017) and `states/u8_14x16.npz` (14x16, -0.75835 ± 0.00006, level with the listed -0.758299 ± 0.000043).

## Sum over three stripe positions (X-hubbard-14x16-three-positions)

- `rshift.py state out [samples per chain] [sweeps between] [burn] [seed]`: energy of sums over shifted copies of a state, on samples of the state itself. Resumable. No new parameters.
- `entry/make_three.py package out` and `entry/wide/rbf_three_positions.py`: the sum psi + sqrt(2) T1 psi + T2 psi as a package for the verifier.
- `entry/wide/cbf_host.cpp` now rebuilds its matrices after a move whose amplitude ratio is below 1e-5. A sum of copies can walk to a zero of one copy, where rank updates lose their digits.
