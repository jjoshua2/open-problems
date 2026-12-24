# Hubbard propagator-backflow engine (CPU)

Work for Q-10, N-11 and X-hubbard-6x48-other-fillings of the [research index](https://github.com/jjoshua2/open-problems/tree/research-index). Research code, not a leaderboard entry by itself; the packages in `entry/` are.

**The state** (`pbf.cpp`, `pbf.py`): one determinant over both spins on stripe orbitals with their moments in the spin plane. A short hopping kernel resolved by the occupations at both ends, a field and a spin-mixing field read off each site and its neighbours, pair and one- and two-site amplitude factors. The formula is on the index under `library/formulas/propagator-backflow-in-plane-stripe.md`.

| File | What it does |
|---|---|
| `build.sh` | builds everything against the OpenBLAS inside NumPy |
| `test_pbf.py 1 1 1` | every 4x4 configuration against NetKet's Hamiltonian and an independent determinant; derivatives; symmetry |
| `ptrain.py` | stochastic reconfiguration on symmetry-tied tables, resumable, `--eval N` for a quick energy |
| `transfer.py` | carries a trained state to another cell, filling or stripe period. **Look at the overlap it prints:** a fit far below e^-1 means the new orbitals are not the trained ones |
| `joint.py`, `jfit.py`, `jmulti.py` | one set of numbers for any list of cells: fit, carry by replaying the orbital steps, compare. Results in `joint-fit/`. **Use this instead of `transfer.py` for a new cell** |
| `compare.py` | energy difference of two states on common samples, about 0.00004 per site in a minute |
| `measure.py` | independent energy from random starts with R-hat, resumable |
| `inner_gain.py`, `counts_gain.py` | which further terms carry local-energy variance, on held-out samples |
| `tangent.py`, `tangent_mix.py` | older screens. `tangent_mix.py` leaves out the spin-mixing field, so use `inner_gain.py` for in-plane states |
| `host.cpp`, `entry/make.py` | log psi for the official verifier as a stand-alone package |
| `entry/8x48`, `entry/6x48_132`, `entry/6x48_120` | trained states, U = 8, periodic |
| `hubbf.cpp`, `train.py`, `test_exact.py`, `check_6x48.py`, `mf.py`, `start.py` | the older particle-hole determinant with neighbour backflow, and the mean-field starts |

The first pair factors and stripe orbitals come from VarBench (github.com/varbench/methods, Apache-2.0) through github.com/alkaplan/qmbl-hubbard-6x48 (Apache-2.0, Devin for Alex Kaplan). The propagator idea is Liu and Zhang, arXiv:2612.11302.
