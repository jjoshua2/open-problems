# Electrons that move in rounds: one state for crystals and liquids, in 2D and 3D

Prepared by an AI system (Claude) for jjoshua2, not checked by a person. Energies in microhartree per electron, lengths in units of rs. Work in progress.

## Check the compiled Laplacian before training

Run `python train/test_crystal_precision.py` before training. This compares
both builds on the archived 69-electron square and checks **both** BCC kernels
against the packaged JAX wavefunction and its derivatives on two saved test
inputs. Append the path to a 113-electron polarized square crystal at rs 75
to check it too.

On a Xeon 8573C with GCC 14 the old 2D float build could match signs, log
amplitudes and gradients yet give a bad Laplacian. On the 64-electron BCC
state even the old **double** build got the log amplitude wrong by different
amounts on different rows and missed the kinetic energy by over 1,600 µHa/e.
Both builds now avoid fast math and strict aliasing, with distinct cache names.
Restart workers and pin the commit and compiler. Separate copies of the
trainer need their own checks. The packaged JAX state and weights are unchanged.

Compare amplitudes, signs and local energies at identical coordinates before
trusting older decisions. If relative amplitudes differ, start fresh chains.
If only local energies differ, rescore saved positions in validated double
precision and repeat affected fits. A historical build with unknown flags
needs an independent check. Passing these probes does not certify near-node
accuracy on a new state.

`compare.py` uses double throughout. Its earlier outlier check could miss a
bias across the whole batch. Training and diagnostic calls to `Engine` default
to double for nonempty `P2` states. Even with the new float flags we found a
37-electron liquid configuration with a 1,085 µHa/e kinetic error against JAX.
Explicit `Engine(inst, p, 'float')` remains available for precision tests.

## The state

    psi = exp(U) det[phi_j(X_i)]        one determinant for each spin

`state.py` is the whole state. It has about 530 numbers at any number of electrons when all spins are alike, about 1,860 with both spins.

- **Rounds.** The coordinates move from x to X in three rounds. In each round every electron sums over its neighbours at their present places: scalars `h`, vectors `v` and tensors `Q`. It adds to U a pair function and products of these sums, and moves along `v`, along `Q v`, and by terms that depend on what each partner sees of its own neighbours (`C`, `A`, `L`).
- **Why rounds.** Log psi of a crystal is, to leading order in 1/sqrt(rs), the action of the path on which the electrons fall back to their lattice sites in imaginary time. A round is a step of this path. The forces on it change with the places of the partners, hence the last kind of term.
- **Order of the crystal.** Close to melting the strength Q of the lattice's density waves, taken over the whole cell, goes up and down as one slow coordinate. The state knows it: a polynomial of Q is part of U at the coordinates of every round, and every round moves the electrons along these waves by a polynomial of Q. These 21 numbers lower 64 electrons in 3D at rs 80 by about 5. A pull of constant strength brings 0.1.
- **Order around each electron.** In a larger crystal the order of the whole cell says little about a single place. The state can also sum over the neighbours of each electron with the lattice's waves as weights, in three windows of the distance: scalars that say how much of the lattice this electron sees, and vectors that point to its planes. They enter like the other sums (`J`, `N`, `O` in U, `x`, `X`, `Y` in the moves; `train/local.py` adds them to a state). What they are worth is not measured yet.
- **Moves that depend on the order.** `D`: the numbers of the moves of a round (120 with one spin, 470 with both) can change with the order around each electron and with its square. The order s_i is the mean, over the electrons within `span` of electron i, of how well each fits the lattice that all form together; with `span` 0 it is Q for all. The powers count from `mid`, so the numbers keep their meaning in other cells. A crystal near melting is at times almost a liquid, and the two need different zeros. `train/grow.py` puts them into a state, and one more round too.
- **Orbitals.** Sums of plane waves. In a crystal one for each class of waves that differ by reciprocal vectors of the lattice; the lowest wave of each class lies in the first Brillouin zone, the higher ones have a share that depends on their energy (three numbers). We began with Gaussians at the sites. Training drove their width through zero: the best determinant is nearly that of free electrons that fill the first Brillouin zone, with a share of about -0.1 for the next waves, and the order of the crystal comes from U and the moves.
- **Both spins in one determinant.** With `joint` psi has one determinant of all electrons, each spin with waves of its own. If both use the same waves, psi is the state of the crystal with all spins alike: antisymmetric in all coordinates, hence also within each spin, with total spin n/2. So every crystal trained with spins alike is at once a state of the cell with equal numbers of up and down electrons, with the same energy (`train/both.py`). At these densities published diffusion Monte Carlo finds the crystals with spins alike and with alternating spins 5 (rs 80) to 0.5 (rs 125) apart. Two determinants are worse here: random starts don't find the order of the spins within the official burn-in.
- **The lattice moves with the electrons.** Its place is read off the phases of its own density waves, so the total momentum is zero and nothing is lost by pinning it.
- **Waves of the spin density** (`cs`, `bs`): for every shell of waves a weight for charge times spin and one for spin times spin, next to the charge times charge weights `c` and `b`, in U and in the first move. Empty by default.
- **Lifts.** Liquids with both spins: pairs of electrons of opposite spin are lifted from occupied to empty waves, with an amplitude that is one law of the lift energy and of the momentum they exchange (12 numbers, `cq`). The law holds in every cell shape. It is the 3D form of the term in `qmbl-heg2d-pair-motion`.
- **Second order** (`P2`, `far`; for liquids, off unless a state has them): the backflow that exp(-tau H) makes is random, so on top of the mean shift of each electron there is the joint motion of two (`W`, a term with two derivatives of the determinant in the same bracket as the lifts) and one electron twice (`S`, a factor exp(-(q.S.q - mean)/2) on every wave q). 12 numbers for each kind of pair. `train/second.py` puts them into a trained state, with start numbers for its density.
- **Pure total spin** (`pure`; for liquids with N_up = N_dn). The Hamiltonian commutes with the total spin, so the ground state of a closed shell has total spin 0. A state with one set of functions for equal and another for opposite spins is not of that kind: at 26 electrons in 2D, rs 10, our best trained state has <S^2> = 0.59, and its part of total spin 0 alone lies 15 lower. With `pure` the total spin is 0 to machine precision, at any size and for the price of the ordinary state: all functions are blind to the spin, electrons of equal spin get the same lifts as those of opposite spins, minus exchange, and `P2` acts on all pairs alike. Forces that depend on the spin are allowed if they contain the exchange of places: `tp`, the sum over pairs of B(r)(1 - P)/2, with P the exchange of the two electrons in the determinants, acts on pairs of total spin 1 only. Its first two functions are contact terms, so both cusps are right. `train/pure.py` makes such a state from an ordinary one, `equal` puts the lifts of equal spins alone (and `tp`) into a state with two kinds of partners. Both are off unless a state has them.
- **Liquid.** Single plane waves. A crystal can also have waves for electrons beyond the number of its sites (57 electrons in the square cell: 56 sites and one wave).
- **Ramp.** `ramp`: random starts have to become crystals within the 2,000 moves of the official burn-in. The exact state has a flat local energy also on the way from disorder to order, and there its logarithm climbs steeply with the order; a state trained at rest knows nothing about it, its local energy is 50 to 100 uHa per electron too high there and the drive towards order too weak. U gets -A n (1 - Q/b)^3 for Q < b, with Q the strength of the lattice's waves at the last coordinates and b near the 4% point of Q at rest. At 64 electrons, rs 80, A 0.31, b 0.55 the chains are about 700 moves ahead and the energy at rest changes by less than 0.03 uHa per electron.

## A start without sampling

For small displacements the state is a Gaussian, and its energy 1/4 sum Tr(w + D / w) needs only the dynamical matrix D of the lattice (`train/theory.py`). Its minimum gives the pair function, the density waves and the width of the orbitals (`train/start.py`). Numbers in U grow like sqrt(rs), moves do not depend on rs.

| Cell | Theory start | Trained | Listed VMC | Published DMC |
|---|---:|---:|---:|---:|
| 3D, 64 electrons, spins alike, rs 80 (bcc) | -9379.9 | -9441.76 ± 0.12 (full run of the verifier's sampler) | -9408.6 | -9443.4 |
| 3D, 32 + 32 electrons, rs 80 (bcc) | | the same function | -9399.3 | -9448.4 |
| 2D, 69 electrons, spins alike, rs 75 | -13440.8 | -13491.5 ± 0.1 (without the order terms) | -13430.5 | |

The value in 2D is from our own sampler, not yet from a full run of the verifier.

Liquids have a theory start too (`train/parquet.py`, `train/carry.py --liquid --fresh`): the pair function for which the energy of exp(U) times free electrons is lowest in the hypernetted-chain sums, for any density, spin and dimension. At short distance it obeys the Schroedinger equation of two electrons in the field of the others, for equal spins that of their relative motion with l = 1; long waves have the zero-point motion of the plasma. 54 electrons in 3D at rs 15 start at -39916 ± 27 with no fitted number and no moves (random-phase approximation: -39779 ± 36, with twice the spread); five steps of training on 86 numbers bring -40262 ± 14 (listed: -40175.0). A liquid can also start from a crystal's numbers, with the short distances from theory, because electrons of a crystal never come closer than about 0.9. Near rs 80 that works (130 electrons: -9428 with no training), at rs 50 it is far worse than the theory start (54 electrons: median -14215 against -14341, with 14 times the spread).

## Total spin and contact: trials at 26 electrons, 2D, rs 10

Each state was trained for a few minutes on four CPU cores; energies are means of all samples with nothing cut off. For comparison: our best state of this cell, trained for hours with 3,262 numbers (`qmbl-heg2d-pair-motion`), has -85738, its part of total spin 0 -85753.

| State | Numbers | Energy | <S^2> |
|---|---:|---:|---:|
| two kinds of partners, trained with a window of 10 median deviations | 1,924 | -85647 ± 13 | |
| pure, without `tp`, same training | 556 | -85629 ± 12 | 0 |
| pure with `tp`, window 50 | 567 | -85690 ± 9 | 0 |
| two kinds, window 50 | 1,924 | -85688 ± 8 | 0.58 ± 0.24 |
| the state above with `equal` and `tp`, 36 steps more | 1,935 | -85714 ± 10 | 0.27 ± 0.06 |

- **Trap.** `train.py` limits local energies to a window around the median. With a narrow window the training does not see what it does to pairs closer than about 0.35 rs, and it spoiled them: at 0.2 rs the local energy went from 2,100 to 22,800 below the median, while the printed energy improved. `--window 50 --push -1` cures it, `train/contact.py` tests for it. States trained with `newton.py` of the pair-motion folder are sound down to 0.2 rs.
- **The last row is no gain of the two terms:** that state was trained longer, and we ran no control without them. Built into the best state of this cell (`qmbl-heg2d-pair-motion`, 3,262 numbers, all free to follow), equal-spin lifts, spin forces and the plain exchange term are forecast to gain 0.0 ± 0.1 each on 98,304 samples. Exchange is right only if the *whole* state is blind to the spin: use `pure`, not `equal` or `tp` alone.
- Not worth it: spin forces that also move the electrons, that act on two electrons jointly or change with the density around the pair (linear forecast 2 each); a fit of the pure form to the logarithm of the projected best state (signs agree at 99.7% of the samples, but the energy is worse than after a few steps of training); functions closer than 0.7 rs in all neighbour sums (`train/finer.py`, 1,026 numbers): no gain in nine steps.

## Files

| File | What it does |
|---|---|
| `state.py` | the state for the verifier (JAX) |
| `states/` | trained weights, one folder for each instance |
| `train/engine.cpp`, `engine.py` | the same function compiled: many walkers at once, derivatives, moves, local energies |
| `train/test_engine.py` | engine against automatic differentiation in twenty-one cases |
| `train/start.py`, `theory.py`, `crystal.py` | start from the vibrations of the lattice |
| `train/parquet.py` | the best pair function of a liquid from theory alone |
| `train/train.py` | training: steps scaled by the measured curvature of the energy. `--hold` keeps numbers that only rare places feel from running away, `--push` gives walkers in false pockets (energies far too low) a high energy, `--stat` hands the measured curvature on to the next run, `--window` sets how far from the median an energy counts, `--guide` samples more densely near the zeros of psi and weights back, `--fast` adds the curvature of a short move |
| `train/shrink.py` | repairs a state whose numbers have run away |
| `train/carry.py` | a trained state as the start for another size, density or spin, a liquid from a crystal too |
| `train/both.py` | a crystal with spins alike as the state of the cell with both spins |
| `train/cell.py` | one cell from start to end: carry, train, checks, our own sampling, the verifier's run |
| `train/local.py` | adds the order around each electron to a state |
| `train/grow.py` | adds moves that depend on the order, or one more round, to a state without changing it |
| `train/second.py` | puts the second-order terms into a trained state, with start numbers for its density and spins |
| `train/pure.py` | a liquid with two kinds of partners as a start of total spin 0 |
| `train/finer.py` | functions at short distance for all sums over neighbours, state unchanged |
| `train/contact.py` | is a state right where two electrons are close? |
| `train/test_second.py` | the second-order terms of `state.py` against brute force |
| `train/compare.py` | energies of two states of one cell and their difference on common samples |
| `train/cost.py` | milliseconds for a value, a move and a local energy, with and without the second-order terms |
| `train/ramp.py`, `freeze.py` | the ramp: put it in and see what it costs at rest; when random starts are crystals |
| `train/starts.py` | do tight clusters of electrons come apart |
| `train/own.py`, `final.py` | our own sampling run; the numbers of a state alone, for the verifier |
| `train/worth.py`, `gain.py` | what each group of numbers of a trained state is worth; what the order around each electron would gain |
| `train/scope.py` | what further terms would gain, before anyone writes them into the engine |
| `train/score.py` | the verifier's own `evaluate()` with the compiled engine, checked against `state.py` in the log |
