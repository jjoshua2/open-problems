# Electrons that move in rounds: one state for crystals and liquids, in 2D and 3D

Prepared by an AI system (Claude) for jjoshua2, not checked by a person. Energies in microhartree per electron, lengths in units of rs. Work in progress.

## Check FCC sampling before training

Run `python train/test_fcc_precision.py` from this directory with JAX x64.
The test compares both compiled builds against packaged JAX on 136 and 181
electrons. It checks signs, log amplitudes for plain and drift moves, the log
returned with local energy, and the drift gradients. Validate the Laplacian
separately before ranking states.

On a Xeon 8573C with GCC 14.2, the original float and double binaries produced
the same log amplitudes while disagreeing with the packaged function. Across
16 test inputs the discrepancy changed by 54 log units at 136 electrons and
203 at 181. Such differences can change sampling probabilities. Restart
workers on the new build and use fresh chains if the old sampler disagrees.
The packaged state and parameters have not changed.

This folder is a copy of `qmbl-gas-rounds` (branch `claude/project-thread-g5l0gb`, 5f95ad60) for partly polarized 3D liquids of 130 to 274 electrons. New here:

- **Waves of the spin density** (`cs`, `bs`): per shell of waves a weight for charge times spin and one for spin times spin, next to the charge times charge weights `c` and `b`, both in U and in the first move. Empty by default, so older states load as before.
- `train/fromq.py` writes a plain state (Slater-Jastrow-backflow with three-body terms, `research/heg3d-fcc/claude-q15` on branch `claude-q15-fcc-20261223`) in the numbers of this one; with `--teach` it adds what training changed in another cell. `train/burn.py` lets the samples settle, `train/compare_plain.py` compares both states part by part.
- **Trainer:** `--hold` keeps numbers that only rare places feel (two electrons that nearly coincide after the first round) from running away; without it samples end in false pockets with energies far too low. `--push` gives walkers in such pockets a high energy. `--stat` hands the measured curvature on to the next run, also at another density. `train/shrink.py` repairs a state whose numbers have run away, `train/pockets.py` lists walkers in pockets.

**Results, 136 electrons in the fcc cell, 85 up and 51 down.** Our own sampling (`train/own.py`), 8,192 fresh samples each. The plain state is the start. The estimate of the exact energy is a formula's, not a bound. The verifier's full run (65,536 samples) is not done.

| rs | this state | plain state | listed VMC | estimated exact |
|---|---:|---:|---:|---:|
| 30 | -22655.0 ± 0.6 | -22613.2 | -22439.0 | -22659.0 |
| 40 | -17636.5 ± 0.4 | -17605.0 | -17477.6 | -17642.4 |
| 50 | -14466.1 ± 0.3 | -14437.9 | -14335.6 | -14472.3 |
| 60 | -12275.6 ± 0.2 | -12250.8 | -12169.3 | -12279.3 |
| 70 | -10670.1 ± 0.1 | -10648.3 | -10578.4 | -10674.2 |
| 80 | -9442.1 ± 0.1 | -9422.1 | -9358.3 | -9444.7 |

**To go on:** `train/chain.sh` carries each density to 184 electrons (115 up, 69 down) and 232 (145 up, 87 down), about ten training steps a cell. Its paths are those of our machine. That part has not been run yet.

## The state

    psi = exp(U) det[phi_j(X_i)]        one determinant for each spin

`state.py` is the whole state. It has about 530 numbers at any number of electrons when all spins are alike, about 1,860 with both spins.

- **Rounds.** The coordinates move from x to X in three rounds. In each round every electron sums over its neighbours at their present places: scalars `h`, vectors `v` and tensors `Q`. It adds to U a pair function and products of these sums, and moves along `v`, along `Q v`, and by terms that depend on what each partner sees of its own neighbours (`C`, `A`, `L`).
- **Why rounds.** Log psi of a crystal is, to leading order in 1/sqrt(rs), the action of the path on which the electrons fall back to their lattice sites in imaginary time. A round is a step of this path. The forces on it change with the places of the partners, hence the last kind of term.
- **Order of the crystal.** Close to melting the strength Q of the lattice's density waves, taken over the whole cell, goes up and down as one slow coordinate. The state knows it: a polynomial of Q is part of U at the coordinates of every round, and every round moves the electrons along these waves by a polynomial of Q. These 21 numbers lower 64 electrons in 3D at rs 80 by about 5. A pull of constant strength brings 0.1.
- **Order around each electron.** In a larger crystal the order of the whole cell says little about a single place. The state can also sum over the neighbours of each electron with the lattice's waves as weights, in three windows of the distance: scalars that say how much of the lattice this electron sees, and vectors that point to its planes. They enter like the other sums (`J`, `N`, `O` in U, `x`, `X`, `Y` in the moves; `train/local.py` adds them to a state). What they are worth is not measured yet.
- **Orbitals.** Sums of plane waves. In a crystal one for each class of waves that differ by reciprocal vectors of the lattice; the lowest wave of each class lies in the first Brillouin zone, the higher ones have a share that depends on their energy (three numbers). We began with Gaussians at the sites. Training drove their width through zero: the best determinant is nearly that of free electrons that fill the first Brillouin zone, with a share of about -0.1 for the next waves, and the order of the crystal comes from U and the moves.
- **The lattice moves with the electrons.** Its place is read off the phases of its own density waves, so the total momentum is zero and nothing is lost by pinning it.
- **Lifts.** Liquids with both spins: pairs of electrons of opposite spin are lifted from occupied to empty waves, with an amplitude that is one law of the lift energy and of the momentum they exchange (12 numbers, `cq`). The law holds in every cell shape. It is the 3D form of the term in `qmbl-heg2d-pair-motion`.
- **Liquid.** Single plane waves. A crystal can also have waves for electrons beyond the number of its sites (57 electrons in the square cell: 56 sites and one wave).
- **Pull.** `pull`: waves of the lattice that are far weaker than in a crystal can pull the electrons, so that random starts freeze sooner. Trained states don't use it: at 64 electrons 93% of the chains are crystals after the 2,000 moves of the official burn-in and the soft shear waves die out within about 1,200 moves, and any pull that acts often enough to help costs energy (1 to 5 at strength 1.5).

## A start without sampling

For small displacements the state is a Gaussian, and its energy 1/4 sum Tr(w + D / w) needs only the dynamical matrix D of the lattice (`train/theory.py`). Its minimum gives the pair function, the density waves and the width of the orbitals (`train/start.py`). Numbers in U grow like sqrt(rs), moves do not depend on rs.

| Cell | Theory start | Trained | Listed VMC | Published DMC |
|---|---:|---:|---:|---:|
| 3D, 64 electrons, spins alike, rs 80 (bcc) | -9379.9 | -9441.7 ± 0.1 | -9408.6 | -9443.4 |
| 2D, 69 electrons, spins alike, rs 75 | -13440.8 | -13491.5 ± 0.1 (without the order terms) | -13430.5 | |

Trained values are from our own sampler, not yet from a full run of the verifier.

Liquids have a theory start too (`train/parquet.py`, `train/carry.py --liquid --fresh`): the pair function for which the energy of exp(U) times free electrons is lowest in the hypernetted-chain sums, for any density, spin and dimension. At short distance it obeys the Schroedinger equation of two electrons in the field of the others, for equal spins that of their relative motion with l = 1; long waves have the zero-point motion of the plasma. 54 electrons in 3D at rs 15 start at -39916 ± 27 with no fitted number and no moves (random-phase approximation: -39779 ± 36, with twice the spread); five steps of training on 86 numbers bring -40262 ± 14 (listed: -40175.0). A liquid can also start from a crystal's numbers, with the short distances from theory, because electrons of a crystal never come closer than about 0.9. Near rs 80 that works (130 electrons: -9428 with no training), at rs 50 it is far worse than the theory start (54 electrons: median -14215 against -14341, with 14 times the spread).

## Files

| File | What it does |
|---|---|
| `state.py` | the state for the verifier (JAX) |
| `states/` | trained weights, one folder for each instance |
| `train/engine.cpp`, `engine.py` | the same function compiled: many walkers at once, derivatives, moves, local energies |
| `train/test_engine.py` | engine against automatic differentiation in five cases |
| `train/start.py`, `theory.py`, `crystal.py` | start from the vibrations of the lattice |
| `train/parquet.py` | the best pair function of a liquid from theory alone |
| `train/train.py` | training: steps scaled by the measured curvature of the energy |
| `train/carry.py` | a trained state as the start for another size, density or spin, a liquid from a crystal too |
| `train/cell.py` | one cell from start to end: carry, train, checks, our own sampling, the verifier's run |
| `train/local.py` | adds the order around each electron to a state |
| `train/pull.py`, `cost.py`, `freeze.py` | the pull: put it in, what it costs; when random starts are crystals |
| `train/starts.py` | do tight clusters of electrons come apart |
| `train/own.py`, `final.py` | our own sampling run; the numbers of a state alone, for the verifier |
| `train/worth.py`, `gain.py` | what each group of numbers of a trained state is worth; what the order around each electron would gain |
| `train/scope.py` | what further terms would gain, before anyone writes them into the engine |
| `train/score.py` | the verifier's own `evaluate()` with the compiled engine, checked against `state.py` in the log |
