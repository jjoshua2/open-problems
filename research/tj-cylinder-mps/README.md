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
| `density.py` | electron density of a saved DMRG state |
| `orders/`, `logs/` | chain orders tried on 8x8, and the logs |

Build the C++ part with `g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC -o libtj.so tj.cpp`.
The 6x16 state (269 MB, sha256 bd27a54b79eaa4ff48b931d23efb24536a682bfea552ed7765b571f19c07d53b) is too large for this repository and not public yet.
The paths in the scripts are those of the machine they ran on.

## 2,400 multiplets (Dec 30)

- `solve_seg.py` continues a finished solve at a larger size with sweeps cut into pieces of a few sites. The state is saved at the end of a piece, every 5 to 10 minutes, and the same command resumes in the middle of a sweep. pyblock2's own repair of a state saved in mid-sweep (`fix_restarting_mps`) has to be switched off for that, because the save is already consistent at its own center.
- `finish_state.sh` exports, packs and contracts the state exactly.
- `accel/` runs the unchanged research verifier 2.10.0 (248067cf) with the amplitudes and local energies of `tj.cpp`: `pair.sh STATE SEED1 SEED2 DIR`. Plan, samplers, saved progress, audit and combine are the verifier's. The provenance also holds the hashes of the adapter, the C++ files and the state, and a finished pair is relabelled accelerated. On the 4x4 cylinder a run killed twice gave the energy of the unbroken run to the last digit.
- Logs in `logs/2400/`.

## One hole on the open 8x8 lattice (Dec 30)

`tJ/square_64_O_h1_J0.333333`, 63 electrons, total spin 1/2. `cyl.py`, `export_tj.py`, `exactE.py`, `tj.cpp` and `make_configs.py` now take an odd electron number; the results for even numbers are unchanged.

- `ghost.py` finishes a state with total spin 1/2 without losing energy in the export. It adds one far spin 1/2 that couples to nothing, so the whole chain is a singlet, and runs one-site sweeps. In a singlet the kept multiplets are the same seen from the left and from the right, so moving the center drops nothing (discarded weight 1e-16). With total spin 1/2 the same move drops about 1.4e-5 per bond and 0.0005 in total energy. A sweep at 2,000 multiplets takes 5 to 7 minutes on 4 cores. It saves inside the sweep and the same command resumes; on 4x4 a killed run gave the same state.
- `pair_any.sh` is `pair.sh` for the states of `tj_any.py`. `instances/` holds the 4x4 test cell, whose exact energy (-6.653209247) the code reproduces.
- Logs in `logs/8x8_h1/`.
- Memory: the verifier exports a kernel that uses `lax.map(batch_size=...)` with a fixed batch of 512, and `KBATCH` samples are contracted at once. At 32 the 8x8 state needs more than 14 GB and the run was killed twice, before it had any samples. `tj_any.py` now takes 8 (6 GB). One exported call costs 20 minutes on 4 CPU cores, because it is always filled up to 512; the accelerated runs make one per start of the first sampler.
- State `tj88h1_G.msgpack` (256 MB, sha256 77295128a9b92bc317375fe6d4aa13ef4c306a715d1b78f45e210dabb987e8b0): exact -0.38011487 per site, pair -0.3801103(29), both runs qualified with a warning about heavy tails.

## Sums over the symmetries of the lattice (Dec 30)

- `symm.py` (t-J), `symm_hub.py` (Hubbard): what does psi_sum(x) = sum over g of chi(g) psi(g x) gain over psi? H commutes with g, so the local energy of the sum needs only the amplitudes and local energies of the images. Samples come from |psi|^2 of the single state and the weights are mixed over the group. `subs.py` reads part of the group from a finished run.
- `tj_sym.py`, `pack_sym.py`, `test_sym.py`: the sum as one flax state with its own kernel, for the verifier. Amplitudes, signs, the C++ images and the verifier's operator agree on 4x4; no full run yet.
- `ghost.py` grows the bond with `GROW=3000 NGROW=1` and copies its save as archives of about 100 MB.
- `dmrg_hub.py` starts the holes of a Hubbard cylinder in chosen columns with `HOLES=2,6,9,13`.
- `sum/`: the same sum in C++ and the accelerated pair for it, on the unchanged research verifier 2.10.0. Pack with `pack_sym.py`, then `sumnpz.py`, then `pair.sh STATE SEED1 SEED2 DIR INSTANCE`; the same line continues a stopped pair. `make_configs_sum.py` writes the reference amplitudes from numpy. On the 4x4 cell with one hole a pair gives -0.4157438(75) per site against the exact -0.4157468 of the summed state.
- `sum-hubbard/`, `test_hub_sym.py`: the same for Hubbard cylinders, on the parameter file of `hub_mps2.py` plus `pack_sym.py`. Tested on 4x4 against images put together by hand, a Hamiltonian written out by hand and the verifier's operator. A 4x4 pair (7 per spin, U = 8, four images) gives -0.702009(18) per site; our own sampling gives -0.701992(31) for the sum and -0.701905(45) for the single state.
- Logs in `logs/symmetry/`.
