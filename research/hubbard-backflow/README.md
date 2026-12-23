# Hubbard backflow engine (CPU)

Work for Q-10 and Q-12 of the [research index](https://github.com/jjoshua2/open-problems/tree/research-index). `hubbf.cpp` samples, measures and differentiates Hubbard states with one particle-hole determinant, pair factors and neighbour backflow; `hubbf.py` wraps it.

- `build.sh`: builds against the OpenBLAS inside NumPy.
- `test_exact.py`: every 4x4 configuration against NetKet's Hamiltonian and an independent determinant.
- `check_6x48.py`: reproduces the published 6x48 states.
- `fit6.py`, `mf.py`, `start.py`: mean-field stripe orbitals fitted to the published 6x48 state, carried to other tori.
- `quick.py`: short energy of a starting state.

The wave-function form, the starting pair factors and the backflow coefficients come from VarBench (github.com/varbench/methods, Apache-2.0) through github.com/alkaplan/qmbl-hubbard-6x48 (Apache-2.0, Devin for Alex Kaplan).
