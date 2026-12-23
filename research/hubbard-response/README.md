# Two-body response on a propagator-backflow Hubbard state (N-04)

psi(x) = psi0(x) [c0 + sum c_k f_k(x)]: psi0 is the one-determinant propagator state of `../hubbard-backflow` (Q-10), and f_k are sums over sites and
bonds of two-electron operators (density, spin, exchange, hops with a spectator, pair hops) placed inside the determinant, after both the creation and the
annihilation side are smoothed by a short imaginary time (0.4). Coefficients depend on the states of the two sites in x and on the place in the stripe.

- `pr118/`: upstream PR #118's state (scidis-discoveries, MIT) in C++, used to separate its two ingredients. `ablate.py`, then `anal.py`.
- `loc.cpp`, `loc.py`: response from scratch. `resp.*`: first version, all distances and several smoothing times.
- `fast.cpp`, `fast.py`: low-rank ratios, exact, about 10 times faster.
- `feats_loc.py`, `lfit.py`, `lmake.py`: linear fit judged on held-out chains. `joint.cpp`, `jtrain.py`: both parts trained together.
- `lfull.py`: energy of the full state from random starts. `entry/`: stand-alone package for the official verifier.
- Tests: `tloc.py`, `tfast.py`, `tjoint.py`, `tresp.py`, `entry/test_entry.py`, `pr118/test_jax.py`, `pr118/tgrad.py`.

`b.sh` builds everything; it expects `pbf.*`, `hubbf.*`, `mf.py`, `start.py` from `../hubbard-backflow` in the same folder and a venv with NumPy.
