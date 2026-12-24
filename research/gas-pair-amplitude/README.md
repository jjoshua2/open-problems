# The pair amplitude of the electron gas, term by term

Which ingredient does a trial state of the electron gas lack most? The random-phase (ring) theory answers it with no fitted number, a trained
state for the 3D gas tests the answer, and the state sets new lowest energies in the dense 3D cells. Made by Claude (AI), not checked by a person.

## The idea

A momentum transfer q lifts an electron from k to k + q and leaves a hole; the pair has the energy d = q²/2 + k·q. In ring theory the ground state
is a sum over two such pairs with opposite q, with the amplitude

    T(d, d') = - V(q) H(d) H(d') / (d + d')

A trial state keeps a polynomial in d and d' instead of the full function:

| order | function of d, d' | ingredient of the state |
|---|---|---|
| 0 | 1 | J: pair function |
| 1 | d + d' | B: backflow, every electron pushes the others aside |
| 2 | d d' | T: correlated motion of two electrons, both derivatives act |
| 2 | d² + d'² | S: second-order backflow, a tensor for each electron, two derivatives on one electron |

`theory/ring.py` finds the best polynomial of each kind for every q and gives the share of the correlation energy that is left (in %):

| | J | J+B | J+B+T | J+B+T+S | third order |
|---|---:|---:|---:|---:|---:|
| 3D, infinite, rs 1 | 6.6 | 1.27 | 0.72 | 0.37 | 0.14 |
| 3D, infinite, rs 5 | 5.0 | 0.85 | 0.46 | 0.24 | 0.09 |
| 3D, infinite, rs 20 | 3.2 | 0.42 | 0.20 | 0.10 | 0.03 |
| 2D, infinite, rs 1 | 6.6 | 1.21 | 0.65 | 0.34 | 0.13 |
| 2D, infinite, rs 5 | 3.6 | 0.47 | 0.22 | 0.11 | |
| 2D, infinite, rs 20 | 1.7 | 0.13 | 0.05 | 0.03 | |
| 3D, 14 electrons, rs 1 | 9.2 | 1.28 | 0.35 | 0.18 | |
| 3D, 38 electrons, rs 1 | 7.9 | 1.32 | 0.58 | 0.30 | |

The ring sum knows nothing of short distances. What two electrons of unlike spin do there appears as **lifts over the Fermi surface** (the idea of
the thread "Plan new physics for new records"): k, l to K, L with K + L = k + l, one number per class of lifts.

## The state

    psi = exp(U) det_up det_dn (1 + P)
    U: contact terms, pair functions, three-electron terms (squares of neighbour sums)
    orbital k of electron i: exp(i k.X_i - k.Z_i.k)      X_i: backflow (B), Z_i: tensor of second order (S)
    P: correlated motion of all pairs (T) + lifts (L)

Every ingredient has its own numbers for like and unlike spins and one number per star of reciprocal vectors. 14 electrons need 176 numbers.

## Results

14 electrons at rs 1, Ha per electron, own sampling. The exact energy is 0.568600(15) (coupled cluster, `../record-book/gas3d`), the correlation
energy -0.037934.

| state | energy | missing, % of the correlation energy | ring theory |
|---|---:|---:|---:|
| J | 0.5718 to 0.5722 | about 9 | 9.2 |
| J+B | 0.569146(65) | 1.44(17) | 1.28 |
| J+B+T | 0.568762(46) | 0.43(12) | 0.35 |
| J+B+T+S and three-electron terms | 0.568734(11) | 0.35(5) | 0.18 |
| the same and lifts | **0.568629(14)** | **0.08(5)** | not covered |
| best listed state (FermiNet, 16 determinants) | 0.568851 | 0.66 | |

## Training

`engine/` is a C++ program with all derivatives in closed form (`make && ./test 7 7 1 4 4 4` checks them against finite differences).
Three things were needed to make Newton steps work with parameters that move the zeros of the state:

- **Curvature.** The usual form, half the mean of grad O_i . grad O_j, has no finite mean for such parameters, because O grows as 1/x next to a zero.
  Close to a zero `curv.hpp` uses the gradients of the derivatives of psi itself instead and joins the two forms smoothly, with the correction term.
- **Sampling** from |psi| times a factor that stays finite on the zeros (`lg` in `wave.hpp`).
- **Noise.** Each mode of the step is shrunk by its signal-to-noise ratio, measured with 16 independent blocks. A small ridge stops runaway combinations.

With the terms T and L the state is finite where a determinant vanishes, but formulas that divide by the determinant lose all digits within 1e-4 of
such a surface. `full` takes psi, H psi and the gradient from four points across it; the JAX state shifts the matrix by a unit rank-one term instead.

`gain` measures what a further ingredient would gain in one step, without noise bias, before anything is trained. `norm` measures how much weight
the linear factor (1 + P) carries: 0.2% at 14 electrons and rs 1, so its lack of size consistency costs nothing there.

    cd engine && make
    ./train_cell.sh 0.9 ../states/sc14_rs1.txt 1 rs0.9          # about 7 minutes on 4 cores
    ./energy 7 7 0.9 24 24 6 6 3 4 4 rs0.9.txt 400000 21

The state for the QMBL verifier is `../../qmbl-heg3d-pair-amplitude` (JAX). `pack.py` turns a parameter file into its checkpoint and `check.py`
compares it with the engine.

    cd qmbl-heg3d-pair-amplitude && python3 pack.py ../research/gas-pair-amplitude/states/sc14_rs1.txt sc14_rs1.npz 24 7
