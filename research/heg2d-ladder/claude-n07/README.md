# 114 electrons on the 2D square: layer strength and refit (index item N-07)

States of [PR 158](https://github.com/quantum-many-body-leaderboard/open-problems/pull/158) (rs 50) and [PR 97](https://github.com/quantum-many-body-leaderboard/open-problems/pull/97) (rs 5). CPU only.

| File | What it does |
|---|---|
| `refit-114b50/`, `refit-114b5/` | the refitted states in entry form: `state.py` (JAX) and `params.npz` |
| `state_refit.py` | the same code, with the layer strengths as parameters. With the old numbers it reproduces both entries to 1e-8 |
| `layer.cpp`, `measure.inc`, `screen.inc`, `eg.py`, `build.sh` | C++ kernels with a Python wrapper: log psi, sampler, local energy split by term. `bash build.sh` needs `pip install scipy-openblas64` |
| `sample.py` | resumable sampler. Example: `python3 sample.py out 50 3.5 1 64 160 .1 12`, or with a coefficient file at the end and 0 as the layer value |
| `ana.py` | compares layer values on stored samples |
| `fit4.py` | linear method over the pair, shell, layer, three-electron and backflow coefficients, chosen on held-out walkers |
| `finals.py` | final energies, split R-hat, autocorrelation, agreement of the two kinetic forms |
| `screen.py` | the verifier's 20 compression maps |
| `check_against_entry.py`, `parity.py`, `t9.py`, `verifier_pieces.py` | checks against the packaged entries, the JAX state, finite differences, and the verifier's own Ewald sum, kinetic energy and symmetry gates |
| `c50_*.npz`, `c5_*.npz` | coefficients after each round. `c50_4` and `c5_5` are the final ones |

**Sampling.** The chain moves in the coordinates before the eight-step map, with weight psi^2 times the map's Jacobian. Proposals are Hamiltonian trajectories guided by the gradient of a cheaper surrogate. The accept step uses the exact weight. All layer strengths share the same samples, because they don't move the nodes.

**Three-electron term.** For six Gaussian widths and for same and opposite spin, V_i is the sum over neighbours of the weighted separation, in units of rs. U = V / sqrt(1 + |V|^2/4) keeps each vector bounded, and the log amplitude gets the sum over i of all 78 products U^c . U^d. The displacement cost of the old layer is set to zero, because the fit wanted a negative one, which isn't safe under compression.
