# The rounds state on GPUs

Prepared by an AI system (Claude) for jjoshua2, not checked by a person. **Nothing here has run on a real GPU yet.** **Not in this version yet:** the second-order terms (`P2`) and the terms of total spin 0 (`pure`, `equal`, `tp`) of `qmbl-gas-rounds/state.py`; this folder follows that file as of commit 5c339955. All checks were made with the same code on a CPU; the speeds and the memory below are worked out, not measured.

This folder does the expensive steps of `qmbl-gas-rounds` (training, our own sampling, the verifier's run) with JAX on one or several GPUs. The state is the same: `state.py` is an unchanged copy, and the state files (`*.npz`) go back and forth between these programs and those of `qmbl-gas-rounds/train`. It has every term of the package of 24 December 2026, evening: any number of rounds, order of the crystal over the whole cell and around each electron (`J`, `N`, `O`, `x`, `X`, `Y`), numbers of the moves that depend on the order (`D`, `mid`, `span`), the ramp, one determinant of all electrons (`joint`), waves of the density and of the spin density (`c`, `b`, `cs`, `bs`), lifts (`cq`).

| File | What it does |
|---|---|
| `run_cells.py` | a list of cells from start to entry on a machine that nobody watches |
| `gas.py` | the state for many walkers at once: log\|psi\| and sign, gradient, derivatives over the numbers, local energy, moves |
| `devices.py` | spreads the walkers over all GPUs, in pieces that fit into memory |
| `train.py` | the training of `qmbl-gas-rounds/train/train.py`: same rule, options and files |
| `energy.py` | the energy of a state with our own sampler (`own.py` there), with a test of the sampler that needs no other program |
| `score.py` | the verifier's own `evaluate()` with log\|psi\| and local energies from `gas.py` in double precision (`score.py` there, same saved blocks) |
| `on_gpu.py` | runs any program of `qmbl-gas-rounds/train` that uses its `Engine` (`carry.py`, `grow.py`, `ramp.py`, `freeze.py`, `starts.py`, `worth.py`, ...) with the GPU code instead of the compiled engine |
| `check.py`, `precision.py` | the GPU code against the compiled engine: small cells with random numbers; a trained state at its own walkers |
| `moves_check.py`, `devices_check.py` | the moves against those of the compiled engine; several GPUs against one |
| `cost.py`, `estimate.py` | operations, memory traffic and working memory of a state, as the compiler counts them, with `time` also the time; hours per cell worked out from these counts |
| `helpers.py`, `state.py` | tables of the Ewald sum, reading and writing of state files; the state itself |

## Install (Linux)

One environment is enough if it has the versions the verifier asks for:

    python3.13 -m venv gpu && . gpu/bin/activate
    pip install -r VERIFIER/requirements.txt
    pip install "jax[cuda13]==0.8.3"          # driver 580 or newer; with an older driver "jax[cuda12]==0.8.3" (525 or newer)
    unset LD_LIBRARY_PATH                      # else it can hide the CUDA libraries that pip brought
    python -c "import jax; print(jax.devices())"     # must list the GPU, not a CPU

Without the verifier the newest JAX works too (`pip install -U "jax[cuda13]" numpy scipy`); its CUDA 12 build is only for cards older than Ampere ([JAX, installation](https://docs.jax.dev/en/latest/installation.html)). Then:

    export GAS_ROUNDS=/path/to/open-problems/qmbl-gas-rounds VERIFIER=/path/to/verifier
    export JAX_COMPILATION_CACHE_DIR=$HOME/.jax_cache      # compiling takes one to a few minutes once for each cell, number of walkers and precision

`g++` is needed only by `check.py`, `precision.py` and `moves_check.py`, which compare with the compiled engine.

**First thing to do on a new card:**

    python check.py                                   # last figures, relative: about 1e-10 in double precision (triangular 12+12: 7e-9), 1e-6 to 3e-4 in single
    python moves_check.py                             # the same random numbers: walkers end at the same places to 1e-8
    python precision.py STATE.npz 16 mixed single     # the same as check.py for a trained state
    python cost.py STATE.npz 64 time                  # what the compiler of this card counts, and the real times: compare with the table below
    python energy.py STATE.npz 40000 e.json           # against the known energy of that state; the last line must give a difference that is zero within its error
    python devices_check.py STATE.npz                 # with more than one GPU

If the times are far from the table, put the measured factors into `estimate.py` before renting anything for long.

## Many cells without anyone watching

    python run_cells.py CELLS.txt --hours 11.5
    python run_cells.py CELLS.txt --table             # what is there so far

`CELLS.txt` has one cell in a line, `SOURCE INSTANCE.json FOLDER [options]`; SOURCE is a trained state of another cell, also one that an earlier line makes, or `theory` (a crystal from the vibrations of its lattice). For example:

    # 64 electrons with the order in the moves and a fourth round, then the larger crystals from it, then a liquid
    banks/64_80r/train.npz  HEG3D/bcc_64_P_64_0_80.json    cells/64_80   --grow "--order 2 --round" --twin HEG3D/bcc_64_P_32_32_80.json
    cells/64_80/train.npz   HEG3D/bcc_216_P_216_0_80.json  cells/216_80
    banks/42_20/train.npz   HEG2D/square_114_P_57_57_20.json  cells/114_20  --liquid --carry "--lifts" --seeds 101,102

The steps are those of `train/cell.py`: start, grow, train, ramp, freeze, starts, final, logpsi, own, score, twin; what they do and all options stand at the top of the file. Each step leaves `FOLDER/step.log` and, when it is finished, `FOLDER/step.done`.

- **Stop and go on.** After `--hours`, or when it gets SIGTERM, everything stops, and the same command goes on from there. Finished steps are skipped. Training goes on from its last full state (`train.npz.run.npz`, every 5 steps), our own sampling likewise (every 5 minutes), the verifier's run from its last saved block. Whatever is lost by a machine that dies is less than that.
- **Failures.** A step that fails is tried once more; if the memory of the card was too small, with half as many walkers at once, up to five times (`FOLDER/shrink` remembers it). Then this cell is left and the next one begins. A line that cannot run is reported and skipped.
- **Crystals that don't freeze.** If more than 30% of random starts have no order at the end of the verifier's burn-in (`--frozen`), its run would fail the settling gate, and is left out. A share of a few percent passed at 64 electrons in 3D.
- **Several cards.** Training uses all cards it sees, `score.py` only one. With several cards start one `run_cells.py` for each, all with the same list and each with its own `CUDA_VISIBLE_DEVICES`; a cell belongs to the one that has locked its folder.
- The list is read again before every cell, so lines can be added while it runs.

At the end, and with `--table`, there is one line for each cell: last energy of the training, share of random starts that did not freeze, clusters that stayed together, our own energy, the verifier's energy with every gate that did not pass. Somebody has to read it before anything is handed in.

## One cell by hand

    # 1. a start: from theory, or from the trained state of another cell
    python on_gpu.py start.py INSTANCE.json start.npz
    python on_gpu.py carry.py SOURCE.npz INSTANCE.json start.npz --walkers 1024
    python on_gpu.py grow.py start.npz grown.npz --order 2 --round          # more numbers, all zero
    # 2. training
    python train.py start.npz train.npz --iters 25 --nw 4096 --clip 0.2 --settle 0.4
    # 3. crystals: the ramp; are random starts crystals before the verifier's burn-in ends (2,000 moves, or 20 N if that is more)? all: do tight clusters come apart?
    python on_gpu.py ramp.py train.npz ramped.npz --share 0.25              # 3D; in 2D --late 0.0725
    python on_gpu.py freeze.py ramped.npz 256 2000
    SLOTS=N python on_gpu.py starts.py ramped.npz 252 5120
    # 4. the numbers alone (params.npz, cfg.npz) and the verifier's check of log psi
    python on_gpu.py final.py ramped.npz FOLDER
    python $VERIFIER/op_verify.py logpsi-check --instance-file INSTANCE.json --state jax:$GAS_ROUNDS/state.py:build --params FOLDER/params.npz --configs FOLDER/cfg.npz
    # 5. our own sampling
    python energy.py ramped.npz 65536 FOLDER/own.json
    # 6. the verifier's sampler, gates and statistics, and once more with its second sampler
    python score.py INSTANCE.json FOLDER/params.npz 101 FOLDER/score1.json 65536
    python score.py INSTANCE.json FOLDER/params.npz 102 FOLDER/score2.json 65536 second

`score.py` prints how far our log|psi| is from `state.py` and our local energies from the verifier's own Laplacian; both belong into the entry. The options `--push`, `--hold`, `--quiet` and `--stat` of the training are those of the package; `train.npz.stat.npz` is the measured curvature for `--stat` of a next cell.

## Memory and speed

**Nothing here was measured on a GPU.** The counts are those of the CPU compiler; the times are worked out from them with the factors in `estimate.py`.

Counts for one walker in single precision: operations in GFlop / memory traffic in GB / working memory in MB (`cost.py INSTANCE.json ...`, `estimate.py`). Crystals: spins alike, three rounds, no lifts, as `start.py` makes them; lifts: liquids with both spins, two kinds of partners, `cq`; "4 rounds and D": what `grow.py --order 2 --round` makes of a crystal.

| Cell | numbers | neighbours | log psi | one move (gradient) | derivatives | local energy |
|---|---:|---:|---:|---:|---:|---:|
| 26, 2D, lifts | 1892 | all | 0.0019 / 0.0012 / 0.078 | 0.0041 / 0.0045 / 0.69 | 0.004 / 0.0041 / 0.55 | 0.082 / 0.056 / 6.5 |
| 42, 2D, lifts | 1904 | all | 0.0049 / 0.003 / 0.19 | 0.01 / 0.011 / 1.8 | 0.0099 / 0.01 / 1.4 | 0.26 / 0.14 / 17 |
| 69, 2D, crystal | 548 | 40 | 0.0074 / 0.0043 / 0.28 | 0.015 / 0.016 / 2.6 | 0.015 / 0.016 / 2.2 | 0.19 / 0.19 / 13 |
| 113, 2D, crystal | 560 | 40 | 0.015 / 0.0079 / 0.52 | 0.031 / 0.03 / 4.7 | 0.031 / 0.031 / 4 | 0.4 / 0.34 / 22 |
| 114, 2D, lifts | 1946 | 40 | 0.019 / 0.011 / 0.71 | 0.045 / 0.042 / 5.6 | 0.044 / 0.041 / 4.6 | 0.79 / 0.62 / 72 |
| 64, 3D, crystal | 527 | all | 0.015 / 0.0071 / 0.39 | 0.03 / 0.025 / 4.7 | 0.029 / 0.023 / 3.8 | 1 / 0.29 / 36 |
| 64, 3D, crystal, 4 rounds and D | 1658 | all | 0.021 / 0.0097 / 0.39 | 0.041 / 0.036 / 6.6 | 0.042 / 0.035 / 5.7 | 1.6 / 0.58 / 71 |
| 216, 3D, crystal | 536 | 81 | 0.087 / 0.041 / 2.6 | 0.19 / 0.15 / 23 | 0.2 / 0.15 / 20 | 7 / 3.1 / 125 |
| 512, 3D, crystal | 548 | 81 | 0.33 / 0.14 / 9.5 | 0.73 / 0.48 / 72 | 0.82 / 0.54 / 69 | 48 / 8.3 / 378 |

States without the new terms cost what they did before (64 electrons: the same counts; for 216 and 512 electrons all but the local energy is taken from the README of the version before, not counted again). A fourth round and the order in the moves (64 electrons, 1,658 numbers) make a move 1.4 and a local energy 2.0 times as expensive, and the local energy needs twice the memory. The local energies of 216 and 512 electrons in the table of the version before (4.0 GFlop / 1.2 GB and 40 / 3.5) were too low, and so were the times worked out from them: the compiler counts what is inside a loop once, and where there are lists of neighbours this function takes the electrons in pieces of 32. `cost.py` now counts it without pieces. Still missing are the sums over the lists of lifts, perhaps 0.1 GB at 114 electrons.

**Estimate.** time = traffic / (0.6 x bandwidth) + operations / (0.3 x peak speed) + determinants (8/3 N^3 operations with their inverse) at 0.25 TFlop/s. The factors 0.6 and 0.3, the speed of the batched factorisations and 0.75 ms as the shortest time for one move of all chains of a sampler are guesses from experience with such codes. Almost everything is limited by memory traffic, so what counts in a card is its bandwidth. The compiler for GPUs merges more loops than the one for CPUs, so the traffic may turn out lower. Columns: milliseconds per walker for one move along the drift, one local energy and one training step (13 gradients, 2 values, 2 sets of derivatives, 1 local energy); then minutes: 25 training steps with 4,096 walkers; the checks (ramp, freeze, starts at their longest); 65,536 samples of `energy.py`; the verifier's run with 65,536 samples in double precision: its moves, its local energies (both with `gas.py`), and the kinetic energies of 256 samples that its gate `kinetic_paths` works out from `state.py` alone, some 15 N dim values of log|psi| for each sample (15 is a guess; one value needs 0.19 GB at 216 electrons and 1.1 GB at 512).

**RTX 4090 (milliseconds per walker, then minutes for one cell, last hours)**

| Cell | one move | local energy | one training step | training | checks | our sampling | verifier: moves | its energies | its kinetic gate | all, hours |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 26, 2D, lifts | 0.0077 | 0.097 | 0.22 | 0.43 | 0.22 | 0.3 | 0.29 | 0.44 | 0.041 | 0.029 |
| 42, 2D, lifts | 0.02 | 0.24 | 0.54 | 1.1 | 0.53 | 0.77 | 1.1 | 1.2 | 0.17 | 0.082 |
| 69, 2D, crystal | 0.031 | 0.34 | 0.82 | 1.6 | 1.2 | 1.2 | 2.8 | 1.2 | 0.78 | 0.15 |
| 113, 2D, crystal | 0.066 | 0.59 | 1.6 | 3.3 | 2.5 | 2.3 | 9 | 2.4 | 3.5 | 0.38 |
| 114, 2D, lifts | 0.075 | 1.1 | 2.2 | 4.4 | 2.2 | 3.1 | 12 | 4.5 | 3.5 | 0.49 |
| 64, 3D, crystal | 0.046 | 0.54 | 1.2 | 2.5 | 2.5 | 1.8 | 4.8 | 4 | 0.93 | 0.27 |
| 64, 3D, crystal, 4 rounds and D | 0.064 | 1 | 2 | 4 | 3.5 | 2.8 | 6.5 | 6.6 | 0.93 | 0.4 |
| 216, 3D, crystal | 0.37 | 5.6 | 11 | 22 | 18 | 15 | 99 | 31 | 37 | 3.7 |
| 512, 3D, crystal | 2.3 | 17 | 53 | 108 | 104 | 77 | 1109 | 168 | 528 | 35 |

**A100 (milliseconds per walker, then minutes for one cell, last hours)**

| Cell | one move | local energy | one training step | training | checks | our sampling | verifier: moves | its energies | its kinetic gate | all, hours |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 26, 2D, lifts | 0.0045 | 0.061 | 0.13 | 0.26 | 0.089 | 0.18 | 0.19 | 0.13 | 0.011 | 0.014 |
| 42, 2D, lifts | 0.011 | 0.16 | 0.34 | 0.67 | 0.18 | 0.47 | 0.34 | 0.35 | 0.047 | 0.034 |
| 69, 2D, crystal | 0.02 | 0.2 | 0.5 | 1 | 0.43 | 0.72 | 0.85 | 0.43 | 0.21 | 0.061 |
| 113, 2D, crystal | 0.046 | 0.36 | 1.1 | 2.2 | 0.9 | 1.6 | 2.8 | 0.78 | 0.96 | 0.15 |
| 114, 2D, lifts | 0.046 | 0.65 | 1.4 | 2.7 | 0.78 | 1.9 | 3.7 | 1.4 | 0.94 | 0.19 |
| 64, 3D, crystal | 0.029 | 0.43 | 0.88 | 1.7 | 0.73 | 1.2 | 1.3 | 0.93 | 0.25 | 0.1 |
| 64, 3D, crystal, 4 rounds and D | 0.04 | 0.76 | 1.4 | 2.7 | 1 | 1.8 | 1.8 | 1.7 | 0.25 | 0.15 |
| 216, 3D, crystal | 0.26 | 3.9 | 8 | 16 | 6.3 | 11 | 31 | 8.4 | 11 | 1.4 |
| 512, 3D, crystal | 2 | 17 | 47 | 96 | 49 | 68 | 409 | 35 | 161 | 14 |

What these tables leave out:

- **Compiling.** Every program compiles its functions for every cell, density, precision and number of walkers: here 10 to 60 s of processor time for each function, about ten functions for a cell, and 1 to 4 minutes for the verifier's own Laplacian of `state.py`; unknown on a GPU. Below some 100 electrons this will take longer than the work itself. `JAX_COMPILATION_CACHE_DIR` helps only when the same command runs again.
- **The step of the training** is solved on the host in double precision: a few seconds for 1,900 numbers on a few cores, so up to a minute or two for 25 steps.
- **Disk.** `score.py` keeps the positions of all samples: 65,536 x N dim x 8 bytes, 0.1 GB at 64 electrons in 3D, 0.8 GB at 512.

**Memory.** `devices.room` chooses how many walkers a card takes at once, so that they fill half of its memory: in single precision 512 and 256 walkers in 2D up to 113 electrons, 512 and 32 with 114 electrons and lifts on 24 GB (512 and 128 on 80 GB), 512 and 128 with 64 electrons in 3D (512 and 256), 256 and 64 with 216 (512 and 128), 64 and 16 with 512 (256 and 64), always out of the three quarters of its memory that JAX takes. `--near` (moves and derivatives) and `--far` (local energy) set them by hand, SHRINK=1 halves them (`run_cells.py` does this by itself when the memory was too small). More at once is not faster once a card is busy.

**Which card.** `score.py` computes in double precision: twice the traffic, and on consumer cards (double precision at 1/64 of the speed) the operations count as well. Up to 114 electrons a cell is a matter of minutes on any card; from 216 on the verifier's run is most of the work and belongs on a data-centre card. In very large cells its number of moves is the problem: N moves between two samples and 20 N at the start.

## Several GPUs

All GPUs that JAX sees are used (`CUDA_VISIBLE_DEVICES` picks some). The walkers are split evenly, so `--nw` and `--walkers` must be multiples of the number of GPUs; `--near` and `--far` count per GPU. Between the GPUs only sums over the walkers are exchanged. The step of the training (a dozen linear systems in the number of trained numbers, 530 to 1,900) is solved on the host in double precision.

## How the local energy is computed, and how to add a term

The rounds are taken one after the other. In each one the Laplacian needs the derivatives of log|psi| over the coordinates before the round (from one backward pass) and the matrix J of derivatives of these coordinates over the electrons (N dim)², which is the only thing carried forward. All sums over electrons are matrix products with J; automatic differentiation is used only on functions of one electron (`own`, `told`, `limit`) or of one pair (`radial`, `view`).

- A new product of the sums of one electron, in U or in its move: add the number to `names` in `Gas.__init__` (in the order of `train/engine.py`) and to the keys at the top of `round` and `round_lap`, and the product to `own`. Nothing else.
- A new radial function: `_radial`. A new function of the pair distance in U: `_pair`.
- A new sum over the whole cell: `waves`, `whole_u`, `whole_move`.
- Numbers of the moves that depend on something else than the order: `at` and `fits`; the derivatives of `fits` are written out in `fits_lap`.
- New positions or phases in the orbitals: `phases`, `last_lap`.

A state with a term that `gas.py` does not know is refused with a message, never computed without it. A new term needs: its key in the list `rest` of `Gas.__init__`, zeros for older states in `complete` of `helpers.py`, a case in `train/test_engine.py`, and `python check.py`.

### A new term at the determinants: `P2`

The second-order terms `P2` (joint motion of two electrons, one electron twice) were being added to the package by somebody else when this was written. `gas.py` has them already, after the definition in the `state.py` of that work of 24 December 2026, 23:00 UTC, and they agree with it (table below); they were not compared with a compiled engine. The `state.py` of this folder does not have them, so a state with `P2` is refused for now. To switch them on:

1. Copy the `state.py` of the package that has `P2` into this folder; `gas.py` takes the widths `WIDTH` from it. `GAS_ROUNDS` must be that package too.
2. If the definition has changed since, change the same in `gas.py`: `fields` makes W for every pair and S for every electron from the last coordinates; `smear` is the factor exp(-(q.S_i.q - mean over the filled waves) / 2) of a wave q in the row of electron i, for the orbitals (`matrix`) and for the empty waves of the lifts (`lifts`); `pairs_moved` is what W adds to the factor 1 + x. The place of `P2` in `s.names` must be that of `train/engine.py`, the keys in `rest` those of `state.py`, and `complete` in `helpers.py` must give older states an empty `P2`.
3. `python check.py` (new cases in `train/test_engine.py` are found by themselves), then `python precision.py STATE.npz 16 mixed single` with a trained state.
4. Value, gradient, derivatives over the numbers and moves need nothing else. The local energy goes a slow way: with `s.closed = False`, `last_lap` takes one second derivative of `last` along each of the N dim columns of J (`trace`), which needs no formula. At 57 electrons with spins alike in 2D the local energy then needs 1.1 GB of traffic for each walker instead of 0.13 (counted), a training step about four times as much as without `P2`, and the verifier's 65,536 energies some 8 minutes on an RTX 4090 or 3 on an A100 (estimated). It grows like (N dim)^3: bearable up to about 120 electrons in 2D, hours of training at 216 electrons in 3D. If that turns out to be too much, write the formulas into `last_lap`, as `lifts_lap` does for the lifts, and set `s.closed`; what `last_lap` has at hand is J (coordinates of the orbitals over the electrons), the inverse matrices and the derivatives of the orbitals.

Any other term of this kind goes the same way. What changes the rows of a determinant belongs into `matrix` (`shares`: weight of every wave, `phases`: its phase). What multiplies psi by a factor 1 + x is a function of the numbers, the inverse matrices, the coordinates and the fields, and becomes one more entry of the list `more` in `last`. Until `last_lap` has its formulas, `s.closed` must be False. `python check.py trace` tests the slow way on the terms that have formulas.

## Precision

Positions are in units of rs and single precision is used for everything but the determinants, the sums of the Ewald energy and the sums over walkers. `--det float32` puts the determinants in single precision too; consumer cards do double precision at 1/32 to 1/64 of the speed, so this matters there. `score.py` works in double precision throughout. GPUs since Ampere multiply matrices in a format with only 10 bits unless told otherwise; `gas.py` sets `jax_default_matmul_precision` to `highest`, which must stay.

Lists of neighbours (cells where they are shorter than 0.7 N) end where the last radial function ends, 3.5 rs in 3D and 4 rs in 2D. If an electron has more neighbours than its list can hold, nothing is computed wrongly: the same is done again with a list 1.6 times as long, which stays (only `score.py` marks such a sample as NaN; its lists are 2.5 times the mean number, and below 220 electrons it takes all pairs).

## What was checked, all on a CPU

**Against the compiled engine of the package** (24 December 2026, evening), small cells with random numbers in every term (`check.py`, three configurations each): largest difference of log|psi|, and of the rest over the largest value. All signs agree.

| Cell, double precision, all pairs | log\|psi\| | gradient | derivatives over the numbers | Laplacian | local energy |
|---|---:|---:|---:|---:|---:|
| bcc 16 alike, moves with the order around each electron and its square (`D`, `mid`, `span`), 3 rounds, ramp | 7.1e-11 | 6.8e-11 | 7.4e-11 | 1.3e-10 | 7.4e-11 |
| bcc 9+7, moves with the order of the whole cell and its square, 2 rounds | 3.3e-11 | 8.3e-12 | 2.9e-12 | 1.3e-11 | 4.4e-12 |
| sc 1+7, moves with the order around, its square | 1.9e-11 | 1.4e-11 | 4.9e-12 | 1.9e-11 | 2.3e-11 |
| triangular 12+12, moves with the order around from the second round on | 3.6e-9 | 3.4e-9 | 3.4e-9 | 6.9e-9 | 3.7e-9 |
| bcc 9+7, one determinant, one contact term for all pairs (`joint`) | 5.5e-11 | 4.8e-11 | 2.9e-11 | 8.6e-11 | 4.1e-11 |
| sc 7+7, lifts, waves of the spin density (`cs`, `bs`) | 1.0e-12 | 2.1e-12 | 1.4e-12 | 2.0e-12 | 5.8e-13 |
| fcc 9+5, the same | 1.0e-11 | 3.2e-12 | 6.3e-12 | 6.6e-12 | 3.7e-12 |
| square 9+9, one kind of partners, the same | 4.0e-12 | 1.0e-12 | 1.1e-12 | 2.1e-12 | 3.5e-12 |
| fcc 14 alike, one round, no sums over neighbours | 1.3e-11 | 1.4e-11 | 1.6e-11 | 1.3e-11 | 1.7e-11 |

The triangular cell is worse because of the compiled engine, not of this code: at that configuration (moving the electrons by 1e-14 changes log|psi| by 1.6e-10) `gas.py` and `state.py` agree to 3.3e-12, the engine and `state.py` to 3.6e-9.

| Check | Result |
|---|---|
| Lists of neighbours (15 of 16, so that the code for lists runs), bcc 16 with the order around, bcc 9+7 with that of the whole cell | the same figures as above; the order itself (which `grow.py` asks for) to 4e-15 |
| Moves with the same random numbers as the compiled engine (`moves_check.py`: 12 moves of 3 walkers, along the drift and plain; bcc 16, bcc 9+7, sc 1+7 with `D`, sc 7+7 with lifts, one determinant) | the same moves are accepted; places differ by at most 5e-13 rs, log\|psi\| by at most 1.0e-10 |
| `P2`: `gas.py` against automatic differentiation of the `state.py` of that work (no engine yet), square 13 alike, sc 7+7 with lifts, bcc 9+7 with one determinant | log\|psi\|, gradient, derivatives over `P2`, Laplacian to 1.1e-13 |
| Single precision, the same random numbers and configurations (`check.py`, words `mixed` and `single`) | log\|psi\| off by at most, and gradient, derivatives over the numbers, Laplacian, local energy relative to the largest value within: sc 7+7 with lifts, determinants in double, 1e-6 (all); bcc 16 with the order around, determinants in double, 2.7e-4 and 2.0e-4; sc 1+7 with the order around, all in single, 2.6e-5 and 2.2e-5; bcc 9+7 with one determinant, all in single, 5.1e-5 and 9.9e-5 |
| Trained crystal with all new terms, 64 electrons, rs 80, four rounds and `D` with the whole cell (64_80g), 4 of its walkers (`precision.py`) | single precision, determinants in double: log\|psi\| off by 7.4e-5 ± 0.9e-5, gradient by 7.8e-7 of its size, derivatives over the numbers by at most 6e-4 of their spread, local energy by at most 0.0006 µHa per electron (own spread 8.0) |
| Trained liquid with both spins and lifts, 27+27 in 3D (l54_15c), 4 of its walkers, the same precision | log\|psi\| off by 5.7e-6 ± 3.6e-6, gradient by 1.2e-6 of its size, derivatives over the numbers by at most 3e-4 of their spread, local energy by at most 0.0043 µHa per electron (own spread 350) |
| Trained crystal of 69 electrons in 2D, rs 75 (69_75r, lists of 40, pieces of 32 electrons), 4 of its walkers, the same precision | log\|psi\| off by 8.5e-6 ± 5.3e-6, gradient by 1.0e-6 of its size, derivatives over the numbers by at most 1.2e-4 of their spread, local energy by at most 0.0002 µHa per electron (own spread 4.0) |
| Crystal of 216 electrons, rs 80, lists of 81, 2 of its walkers, the same precision | log\|psi\| off by 1.7e-4 ± 1.5e-4, gradient by 1.1e-6 of its size, derivatives over the numbers by at most 1.4e-2 of their spread (known from two walkers only), local energy by at most 0.0004 µHa per electron (own spread 28) |
| `energy.py` on the trained 64-electron crystal with all new terms (64_80g), 256 samples | -9441.6 ± 0.9 µHa per electron; the last ten steps of its training with the compiled engine -9441.0 ± 0.1; two forms of the kinetic energy differ by -8 ± 18 |
| Every kind of state found on this machine (24 kinds among 79 files; 21 to 216 electrons, 2D and 3D, both spins, lifts, one determinant, ramp, `D` around and with the whole cell) at one of its own walkers | log\|psi\| against `state.py` in double precision to 5.7e-13, signs agree. Three more files of an old kind (`pull`) are refused |
| Training against `train.py` of the package (through `on_gpu.py`), same start and random numbers, 64 walkers, --quiet 1 --hold 1e-2 --push 0.7 --most 0.5, then --stat | the printed lines agree: energies of the first two steps to all digits, of the third -19746.97 and -19747.17 (error 45), size of the step, held numbers and gain to 1e-3 or better |
| Two devices (two halves of a CPU, `devices_check.py`), with the verifier's JAX 0.8.3 | energies, gradients, derivatives and their products as on one, to 1.4e-7 |
| `run_cells.py`, two copies at once on a list of four lines: a 16-electron crystal in 2D from theory (four rounds and `D`; 64 walkers, 4 steps of training, all checks, our own sampling, the verifier's run with 4,096 samples), the same crystal at another density with `--stat` up to `freeze`, two lines that cannot run | stopped by `--hours` in the training and by SIGTERM in the ramp and in the verifier's run, and the same command went on each time; finished steps and the cell locked by the other copy were skipped, bad lines reported; the verifier's check of log\|psi\| passed. The verifier's run finished: all its tests of the state passed (its tests of the statistics did not, with so few samples of a state that is hardly trained), log\|psi\| as `state.py` to 4e-11, local energies as its own Laplacian to 3.4e-14 Ha on 8 samples; the same with the Laplacian `revrev` that `score.py` takes above 70 electrons (METHOD=revrev). The twin with both spins took over the positions and gave the same energy to all digits. Lack of memory (half as many walkers at each attempt) and failing steps (two attempts, then the next cell) were tried with stand-in programs. The energies of such a tiny run mean nothing |

**With the version before the new terms** (not repeated with this one: the formulas for the old terms are the same, but `gas.py` was changed in many places):

| Check | Result |
|---|---|
| Trained crystal, 216 electrons, rs 80, lists of 81, 4 walkers | double precision: log\|psi\| to 5e-12; determinants in single precision too: local energy off by at most 0.0006 µHa per electron |
| 512 electrons (numbers of the 216 state), 2 walkers | single precision, determinants too: log\|psi\| off by 8.8e-4 ± 2.1e-4, local energy by at most 0.0017 µHa per electron (own spread 7.9) |
| 2,048 walkers of a 16-electron crystal, 100 moves | acceptance 0.608 (engine 0.610), mean log\|psi\| 16.95 ± 0.04 (16.92 ± 0.04), potential energy -21063 ± 7 (-21054 ± 7) |
| Energy of that state | `energy.py` -19854.2 ± 2.5, `own.py` with the engine -19850.1 ± 3.2, `score.py` -19851.6 ± 7.3 |
| Training, 5 steps, 2,048 walkers | engine -19811.6, -19827.9, -19820.0, -19845.6, -19850.4; this code -19799.5, -19824.7, -19827.2, -19843.2, -19853.2 (errors 3 to 6) |

An error of the version before, corrected here: `on_gpu.py` gave positions folded back into the box, so an electron that crossed the edge counted as a long jump, and the package's `train.py`, `worth.py`, `gain.py` and `scope.py` run through it found a curvature far too small.

**Not checked:** anything on a real GPU (speed, memory, compile time, what happens when its memory is too small); a training to the end with this version and the energy that comes out of it; a whole run of the verifier (65,536 samples) with this version, and its second sampler; cells above 216 electrons with this version; `P2` in single precision, in the moves and against a compiled engine; more than two devices.
