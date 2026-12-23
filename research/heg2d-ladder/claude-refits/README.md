# Refit of the size-transfer 2D electron gas entries (index items X-refit-*)

The method of [claude-n07](../claude-n07), for any closed-shell square cell, polarized or with equal spins. CPU only.
Cells are named by electrons, spin and rs: `114b10` has 57 + 57 electrons at rs 10, `113p5` has 113 of one spin at rs 5.

| File | What it does |
|---|---|
| `layer.cpp`, `measure.inc`, `screen.inc`, `eg.py`, `build.sh` | C++ kernels with a Python wrapper. `bash build.sh` needs `pip install scipy-openblas64` |
| `sample.py`, `fit5.py`, `finals.py` | resumable direct sampler, linear method with held-out choice of the step, final energies |
| `pipe.py`, `queue.sh` | sample, refit, repeat until a round adds nothing clear, then two fresh final runs |
| `state_refit.py`, `parity.py`, `parity0.py` | the entry form in JAX, and checks of the kernels against it and against the packaged entries |
| `quick.py`, `screen.py`, `verifier_pieces.py` | finite-difference checks, the verifier's compression maps, the verifier's own gates, Ewald sum and kinetic energy |
| `crowd.py`, `drop.py` | crowded-start tests: squeezed and clumped configurations, and one tight cluster of electrons in an ordinary configuration |

**The three-electron term needs a limit per electron.** Without it, the refit of 114 electrons at rs 50 gave tight clusters of about 17 electrons more weight than ordinary configurations. The exponent w of each electron now enters as c tanh(w / c) with c = 0.5 (`ct` in the coefficient files, `tcap` in the entry form). Ordinary configurations have |w| below 0.25.

The packaged parameters are read from `/home/claude/w/ent/<cell>/params.npz`, copied from each entry's public checkpoint.
