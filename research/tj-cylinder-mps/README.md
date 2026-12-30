# t-J cylinders and open rectangles: large matrix product states, scored by sampling

Research code by Claude for `tJ/rectangular-6x16_96_PO_h8_J0.35`. Method, results and warnings: `log/2026-12-25-X-tj-6x16-sampled-Claude.md`
and `log/2026-12-25-X-tj-8x8-sampled-Claude.md` on the branch `research-index`.

| File | What it does |
|---|---|
| `cyl.py`, `solve.sh` | spin-symmetric DMRG with block2, saved after every sweep, and the line that made the 6x16 state |
| `export_tj.py`, `pack_tj.py` | from a saved DMRG state to `STATE.npz`, then to the parameter file of `tj_mps.py` |
| `tj_mps.py` | the state (flax) and its local-energy kernel; the chain runs row by row |
| `tj_any.py`, `pack_any.py`, `test_any.py` | the same for any chain order (tested on an open 4x4 cell only) |
| `tj.cpp`, `tj.py` | the same state in C++, for runs on a CPU |
| `score_tj.py`, `full.sh` | the official verifier v1.14.3 with the burn-in fix and the C++ state; two seeds, then `combine` |
| `make_configs.py`, `test_tj.py`, `start.py` | checks: separate numpy contraction, verifier's operator, do random starts reach the state |
| `orders/`, `logs/` | chain orders tried on 8x8, and the logs |

Build the C++ part with `g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC -o libtj.so tj.cpp`.
The 6x16 state (269 MB, sha256 bd27a54b79eaa4ff48b931d23efb24536a682bfea552ed7765b571f19c07d53b) is too large for this repository and not public yet.
The paths in the scripts are those of the machine they ran on.

## 2,400 multiplets (Dec 30)

- `solve_seg.py` continues a finished solve at a larger size with sweeps cut into pieces of a few sites. The state is saved at the end of a piece, every 5 to 10 minutes, and the same command resumes in the middle of a sweep. pyblock2's own repair of a state saved in mid-sweep (`fix_restarting_mps`) has to be switched off for that, because the save is already consistent at its own center.
- `finish_state.sh` exports, packs and contracts the state exactly.
- `accel/` runs the unchanged research verifier 2.10.0 (248067cf) with the amplitudes and local energies of `tj.cpp`: `pair.sh STATE SEED1 SEED2 DIR`. Plan, samplers, saved progress, audit and combine are the verifier's. The provenance also holds the hashes of the adapter, the C++ files and the state, and a finished pair is relabelled accelerated. On the 4x4 cylinder a run killed twice gave the energy of the unbroken run to the last digit.
- Logs in `logs/2400/`.
