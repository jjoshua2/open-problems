# Dense 2D electron gas, rs 0.1 to 2 (index item X-dense-2d-gas)

Pair, shell, three-electron and backflow states for the cells that upstream PR 86 holds as bare determinants, and for 114 electrons at rs 1. CPU only. Results are added as the runs finish.

| File | What it does |
|---|---|
| `state.py` | the entry form in JAX: `build(instance) -> f(params, x)` |
| `params/` | one checkpoint per cell |
| `layer.cpp`, `measure.inc`, `screen.inc`, `eg.py`, `build.sh` | the N-07 kernels, with the coordinate map switched off (`flat`). `bash build.sh` needs `pip install scipy-openblas64` |
| `dense.py` | direct sampling and linear-method refit. `PLAIN=1` keeps pair, shells and short backflow only |
| `transfer.py` | carries a state to a denser gas |
| `startrpa.py` | smooth start for rs 1 and above; below that, start from the bare cusp (no `START`) |
| `mp2.py`, `mp3.py` | exact energy through second and third order at fixed electron number |
| `laws.py` | pair function per shell, turned into Gaskell's form |
| `export.py` | writes a checkpoint and checks `state.py` against the kernels |

Two traps:

- **Far images.** With two Gaussian images per axis, the far one changes side at zero separation. The jump is about exp(-0.99 N), which fails the verifier's kinetic check at 18 electrons. Three images fix it.
- **Raw powers in the solver.** The radial powers are nearly parallel, so the solver's ridge blocks real improvements. Orthonormal combinations fixed a fit that was stuck 15 mHa too high.
