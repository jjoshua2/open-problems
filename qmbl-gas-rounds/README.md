# Electrons that move in rounds: one state for crystals and liquids, in 2D and 3D

Prepared by an AI system (Claude) for jjoshua2, not checked by a person. Energies in microhartree per electron, lengths in units of rs. Work in progress.

## The state

    psi = exp(U) det[phi_j(X_i)]        one determinant for each spin

`state.py` is the whole state, about 280 to 530 numbers at any number of electrons.

- **Rounds.** The coordinates move from x to X in three rounds. In each round every electron sums over its neighbours at their present places: scalars `h`, vectors `v` and tensors `Q`. It adds to U a pair function and products of these sums, and moves along `v`, along `Q v`, and by terms that depend on what each partner sees of its own neighbours (`C`, `A`, `L`).
- **Why rounds.** Log psi of a crystal is, to leading order in 1/sqrt(rs), the action of the path on which the electrons fall back to their lattice sites in imaginary time. A round is a step of this path. The forces on it change with the places of the partners, hence the last kind of term.
- **Order of the crystal.** Close to melting the strength Q of the lattice's density waves, taken over the whole cell, goes up and down as one slow coordinate. The state knows it: a polynomial of Q is part of U at the coordinates of every round, and every round moves the electrons along these waves by a polynomial of Q. These 21 numbers lower 64 electrons in 3D at rs 80 by 4.5. A pull of constant strength brings 0.1, an order that each electron sees around itself about half.
- **Orbitals.** Sums of plane waves. In a crystal one for each class of waves that differ by reciprocal vectors of the lattice; the lowest wave of each class lies in the first Brillouin zone, the higher ones have a share that depends on their energy (three numbers). We began with Gaussians at the sites. Training drove their width through zero: the best determinant is nearly that of free electrons that fill the first Brillouin zone, with a share of about -0.1 for the next waves, and the order of the crystal comes from U and the moves.
- **The lattice moves with the electrons.** Its place is read off the phases of its own density waves, so the total momentum is zero and nothing is lost by pinning it.
- **Liquid.** Single plane waves. A crystal can also have waves for electrons beyond the number of its sites (57 electrons in the square cell: 56 sites and one wave).
- **Pull.** `pull`: far from a crystal U can pull the electrons towards the waves of the lattice. A crystal does not feel it, but random starts freeze within the burn-in of the official sampler.

## A start without sampling

For small displacements the state is a Gaussian, and its energy 1/4 sum Tr(w + D / w) needs only the dynamical matrix D of the lattice (`train/theory.py`). Its minimum gives the pair function, the density waves and the width of the orbitals (`train/start.py`). Numbers in U grow like sqrt(rs), moves do not depend on rs.

| Cell | Theory start | Trained | Listed VMC | Published DMC |
|---|---:|---:|---:|---:|
| 3D, 64 electrons, spins alike, rs 80 (bcc) | -9379.9 | -9440.7 ± 0.2 | -9408.6 | -9443.4 |
| 2D, 69 electrons, spins alike, rs 75 | -13440.8 | -13491.5 ± 0.1 (without the order terms) | -13430.5 | |

Trained values are from our own sampler, not yet from a full run of the verifier.

## Files

| File | What it does |
|---|---|
| `state.py` | the state for the verifier (JAX) |
| `states/` | trained weights, one folder for each instance |
| `train/engine.cpp`, `engine.py` | the same function compiled: many walkers at once, derivatives, moves, local energies |
| `train/test_engine.py` | engine against automatic differentiation in five cases |
| `train/start.py`, `theory.py`, `crystal.py` | start from the vibrations of the lattice |
| `train/train.py` | training: steps scaled by the measured curvature of the energy |
| `train/carry.py` | a trained crystal as the start for another size, density or spin |
| `train/pull.py`, `cost.py`, `freeze.py` | the pull: put it in, what it costs, when random starts are crystals |
| `train/scope.py` | what further terms would gain, before anyone writes them into the engine |
| `train/score.py` | the verifier's own `evaluate()` with the compiled engine, checked against `state.py` in the log |
