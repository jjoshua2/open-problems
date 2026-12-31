# Two-body response fitted on a small cell and carried to 6x48

Work for X-hubbard-response-6x48-dilute on the `research-index` branch. U = 8, periodic, no t'. The state is the propagator determinant of `../hubbard-backflow` times the two-body response of N-04 (branch `claude-n04-spin-order-sum-20261223`, `research/hubbard-response`), whose engine files are copied here (`fast.*`, `loc.*`, `joint.*`, `fit.py`, `lfit.py`). `fast2.cpp` is Q-10's faster version with a fix: the sums kept for local energies left out exchange moves, so they are dropped after each energy.

| File | What it does |
|---|---|
| `cells.py` | every number on a reference lattice, mapped to any torus, for any stripe period |
| `afit.py` | fits the determinant alone on a small cell |
| `rfit.py` | trains the determinant and the response together; `--anchor` and `--resp` take them from a run on another cell |
| `rcarry.py`, `rfinal.py` | state file on another cell without training (one factor refitted), or after training there |
| `rmeas.py` | energy from fresh random starts |
| `starts2.py`, `starts3.py`, `hidden.py` | crowded starts; checks whether large log psi is real or rounding |
| `pack.sh`, `off.sh` | package for the official verifier, resumable official run |
| `entry/6x48_132`, `entry/6x48_120` | the two packages |
| `runs/` | states and logs; `q1.sh` to `q6.sh` are the exact commands |

Copy `pbf.*`, `hubbf.*`, `mf.py` and `start.py` from `../hubbard-backflow` next to these files, then `bash build.sh`.

The `fast_host.cpp` inside the two packages is put together from the engine files at commit e2b049a of N-04's branch, a faster version with the same amplitudes.

On a machine with a GPU the packages run `jax_host.py`, written for the 8x48 state (branch `claude-q10-hubbard-backflow-20261223`, commit da59803c) and used here unchanged; otherwise the C++. `entry/gpu-tests/` compares the two on a CPU, since we have no GPU: run its scripts from inside a package folder.

**8x48, 176+176 electrons (1/12 holes)**, `entry/8x48/`: the 6x16 state (44+44) carried whole, then 24 + 10 training steps there (`q7.sh` to `q9.sh`). The mean-field start is an open shell at this filling, so `cells.py` fills a closed four-fold level at kx = +-pi/4 instead (`FILL`); `shell.py`, `shell2.py` and `shtest.py` compare it with other fillings. The training uses `fast2.cpp` of branch `claude-q10-hubbard-backflow-20261223` (commit 251dd0d) in single precision for energies (`libq2float.so`).

**Ten more steps on 8x48** (`q12.sh`, Dec 30): learning rate 0.06, 6,144 samples a step, from the last step of `U176`. `pmeas.py` compares two states on the same configurations: half of the chains sample one state, half the other, each reweighted to the other, errors from a jackknife over chains. The new state (`runs/V176.npz`, average of its last steps with `rfinal.py`) is no lower than `g176.npz`; see `runs/p176.log`.

**Sum of three stripe positions on 8x48** (`entry/8x48-three-positions`, `runs/three-positions`, Dec 30): the frozen state plus sqrt(2) times and once its copies shifted by one and two sites along the stripes' period, no new parameters. `scr.py` (from the 16x16 thread) evaluates all shifts on the parent's samples, `mix.py` reads the same data with bounded weights: 0.000106(18) per site lower. `toy.py` tests `mix.py` against exact sums on 48 states. `mkref3.py` and `chain3.py` test the package.
