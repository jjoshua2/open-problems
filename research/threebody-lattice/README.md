# Three-site amplitude factors on Hubbard

Work for N-10 of the [research index](https://github.com/jjoshua2/open-problems/tree/research-index): does the three-electron field that helped the electron gas lower Hubbard energies? The result is in the index, `log/2026-12-23-N-10-CLAUDE.md`. Research only, no entry.

Build with `../hubbard-backflow/build.sh`, then `build.sh` here (`PY=` picks the Python).

**Small cells, exact sums, no sampling**

- `lat.cpp`, `cell.py`: Hubbard tori of 10, 16 and 18 sites in the fully symmetric subspace, Hamiltonian and exact energy. `python cell.py` reproduces -17.51037 (4x4, 5+5) and -11.86884 (4x4, 7+7) at U = 8.
- `model.py`: pairing determinant with neighbour backflow, all pair factors, doublon-holon counts and the three-site terms, optimised with an exact linear method.
- `run.py CELL N IRREP U 0 SETS...`: every set to convergence, one line each in `res/`, finished sets are skipped. `table.py` sums them up; `guide.py` finds a start when random ones fail.
- `t_model.py`, `t_feat.py`: derivatives, lattice symmetry, and the terms against a literal triple sum.

**Large cells, on top of a published backflow state**

- `sample.py STATE BATCHES`: samples and stores every kinetic term, so extra factors can be scored later without the determinant. Resumes after a kill.
- `fit.py`, `fit2.py`: linear-method fit on 48 of 64 chains, energy change on the 16 left out, four times. `ext.h`, `ext.py`: the longer-range versions.
- `dress.py`: samples the changed state directly (`dress.py test` checks it against a full sum on 4x4). `confirm.py`: paired change from independent samples.
- `test_big.py`, `test_ext.py`: every feature and every change under a hop against a recount.

`load()` in `big.py` reads the 6x48 states from [alkaplan/qmbl-hubbard-6x48](https://github.com/alkaplan/qmbl-hubbard-6x48) (Apache-2.0; two of the three are VarBench's), cloned to `/home/claude/ext`.

`results/`: all small-cell runs, the fit tables, and `lam1_n132.npy`, the 205 stored coefficients of the best version (195 independent), in the order of `geom()["names"] + spec()["names"]`.
