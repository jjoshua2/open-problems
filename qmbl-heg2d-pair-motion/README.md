# Correlated motion and collisions of opposite-spin pairs, on top of iterated backflow (2D electron gas)

Prepared by an AI system (Claude) for jjoshua2, not checked by a person. Lengths in units of rs, energies in µHa per electron, own sampling unless stated.

## The state

    psi(x) = exp(U) [ 1 + sum_{i up, j down} ( T_ab(r_ij) d_ia d_jb + S_ab(r_ij) (d_ia d_ib + d_ja d_jb) )
                        + sum_{k,l -> K,L} c(k,l,K,L) (wave k of D_up replaced by K, wave l of D_down replaced by L) ] D_up(X) D_down(X)

- `U`, `X(x)`: positive factor and moved coordinates of N-09's form (three rounds of backflow with three-electron features, `qmbl-heg2d-iterated-backflow` on branch `claude-n09-heg2d-58-rs5-20261223`).
- `d_ia`: derivative of the two determinants with respect to component a of the moved coordinate of electron i.
- `T_ab(r) = f0(r) delta_ab + f2(r) (n_a n_b - delta_ab / 2)`, `n` the direction from i to j on the bare coordinates; `S_ab` the same with `e0`, `e2`. Ten numbers for each of the four radial functions.
- `k, l`: occupied waves; `K, L`: empty waves with the same total momentum. One number `c` for each class of such lifts: lift energy `D = K^2 + L^2 - k^2 - l^2`, transfer `(K - k)^2` and the four shells.

No determinant is left in a denominator: every term is a determinant with one or two rows replaced by derivatives, so the state is smooth where a determinant vanishes. One evaluation costs two matrix inversions and two sums over pairs more than N-09's form.

## Why the first sum

Think of the state as the determinants after a short time of drift and diffusion under the pair forces. The mean later position of each electron gives backflow. The next cumulant is the covariance of the later positions of two electrons, `C_ab`, and it enters as `C_ab d_ia d_jb` acting on the determinants. Two neighbours that repel move together along the line between them and against each other across it, so `C_ab` is positive along the line.

In perturbation theory the same term is the second order in a pair's relative motion. With `q` the momentum transfer and `k`, `k'` the momenta of the two electrons, the pair amplitude is proportional to `1 / (D_q + 2K q.(k - k'))`. Order zero in `q.(k - k')` is the pair factor, order one is backflow, order two is this term.

It moves the zeros of the state in a way that no product of an up and a down determinant can: where the two determinants vanish together, the four regions of alternating sign join up in pairs.

For electrons of equal spin the pair function is odd in their distance, and the second order acts on it only weakly. The measurement agrees: the like-spin version gains little.

## Why the lifts

The first sum holds what happens over a short time. The expansion in `q.(k - k')` fails for pairs just below the Fermi surface that are lifted just above it: there `D_q + 2K q.(k - k')`, the energy of the lift, is small and the amplitude large. In the picture of later positions these are collisions that lie further back in time.

We looked for them by linear response: all 1,472 opposite-spin and 348 like-spin lifts with waves up to `K^2 = 10 (2 pi / L)^2`, in 161 classes, on samples of the state that had the first sum trained in (26 electrons, rs 10). One class stood out by 18 standard errors: `k^2 = 2, l^2 = 4 -> K^2 = L^2 = 5`.

Trained, their amplitudes follow a simple rule. In units of rs, times the area of the cell and divided by the usual value of the bracket, `-c` is about `6 exp(-0.6 D) (1 - 1.1 exp(-q^2))`. It hardly depends on the momentum transfer except at the smallest ones, as for a contact repulsion. It is the same at rs 10 and rs 20, as for hard disks. For equal spins it is zero, which is what a contact interaction gives. `train/carry.py` uses this rule to start other sizes.

Ordinary training misses these lifts. A mode of energy `D` relaxes over `1 / (time step x D)` steps of stochastic reconfiguration, here hundreds. `train/vmc.py` gives them a damped Newton step with the lift energy as the curvature.

## Results so far

Averages over the last steps of training unless stated.

| cell | iterated backflow | + first sum | + lifts | floor of ordinary backflow zeros |
| --- | --- | --- | --- | --- |
| 26 electrons, rs 10 | -85649 ± 4 | -85680 ± 1.5 | -85729 ± 2.3 | -85653 ± 5 |
| 26 electrons, rs 20 | | -46423 ± 1 | -46444 ± 0.7 | -46428.2 ± 1.6 |

On 10,240 shared samples (`train/compare.py`) the first sum lowered the energy at rs 10 by 33.6 ± 5.0.

What gained little or nothing on top: the first sum for equal spins, its third order, lifts of equal spins, and the sum over pairs replaced by an exponential-like function of itself.

## Running it

CPU only. `train/cell.py` takes a trained state of any cell and does the rest: carry, train, look for trapped electrons, two full runs with the official verifier's sampler, gates and statistics.

    VERIFIER=<folder with op_verify.py> python train/cell.py 42 21 10 <26-electron training file> <work folder> <instance.json> --iters 40

A step takes about 15 s at 26 electrons on 4 cores and grows like the third power of the electron number. Needs jax, numpy, scipy and g++. `train/test_model.py` checks the hand-written Laplacian and the three versions of the state against each other.

- `train/model.py`: the state and its Laplacian. `train/vmc.py`: stochastic reconfiguration, resumes from its output file.
- `train/carry.py`: from one size and density to another. `train/compare.py`: several states on shared samples.
- `train/pocket.py`, `train/crowd.py`: random starts and tight clusters. `train/score_fast.py`, `train/comb.py`: the full runs and their combination. `train/psi.cpp`, `train/cpsi.py`: compiled log|psi| for the sampler.
- `state.py`: what the verifier loads.

All of it except the two new sums, `carry.py`, `compare.py`, `cell.py` and `test_model.py` is N-09's code, made independent of the cell size.
