# Correlated motion and collisions of opposite-spin pairs, on top of iterated backflow (2D electron gas)

Prepared by an AI system (Claude) for jjoshua2, not checked by a person. Lengths in units of rs, energies in µHa per electron, own sampling unless stated.

## The state

    psi(x) = exp(U) [ 1 + sum_{i up, j down} ( T_ab(r_ij) d_ia d_jb + S_ab(r_ij) (d_ia d_ib + d_ja d_jb) )
                        + sum_{k,l -> K,L} c(k,l,K,L) (wave k of D_up replaced by K, wave l of D_down replaced by L) ] D_up(X) D_down(X)

- `U`, `X(x)`: positive factor and moved coordinates of N-09's form (three rounds of backflow with three-electron features, `qmbl-heg2d-iterated-backflow` on branch `claude-n09-heg2d-58-rs5-20261223`). Since 2026-12-24 both also hold the six longest waves of the spin density, next to those of the density.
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

Trained, their amplitudes follow a simple rule. In units of rs, times the area of the cell and divided by the usual value of the bracket, `-c` is about `6 exp(-0.6 D) (1 - 1.1 exp(-q^2))`. It hardly depends on the momentum transfer except at the smallest ones, as for a contact repulsion. It is the same at rs 10, 20 and 30 within the errors (`train/rule.py`), as for hard disks. For equal spins it is zero, which is what a contact interaction gives. `train/carry.py` uses this rule to start other sizes.

A list of classes runs out of reach as the cell grows. 200 classes hold every lift up to `D = 7.7` at 26 electrons, 6.0 at 42, 4.3 at 58 and 2.2 at 114. By the rule above that is 97%, 94%, 70% and 17% of the weight `sum c^2 D`. So the state can also hold all lifts at once (parameter `cq`, `train/cell.py ... --law 1`):

    c(k,l -> K,L) = sum_{m,j} g_mj exp(-b_m D) exp(-s_j q^2) / (pi N),    b = 0.3, 0.6, 1.2    s = 0, 0.25, 1, 4

These 12 numbers do not depend on the size of the cell. `D` is a sum over the two electrons, so for each `b_m` the sum over all lifts splits into one sum over the momentum transfer `q` of `A_up(q) conj(A_down(q))`, where `A(q) = sum_k exp(-b_m (|k+q|^2 - k^2)) (wave k replaced by k + q)` is the density wave `q` of one spin as it was a time `b_m` ago. That takes about as long as the other parts of the state: 4% more per value at 26 electrons, 9% at 42. Lifts of one electron go up to an energy of 8. Fitted to the trained list at 42 electrons, rs 30, the 12 numbers reproduce all but 2 of the 41 µHa that the lifts are worth. The list stays in the state and holds only the deviations. `train/test_law.py` checks the rule against a plain sum over every lift, and the compiled code against automatic derivatives.

Ordinary training misses these lifts. A mode of energy `D` relaxes over `1 / (time step x D)` steps of stochastic reconfiguration, here hundreds. `train/vmc.py` gives them a damped Newton step with the lift energy as the curvature.

What screening theory says about both sums is worked out in `research/gas-pair-amplitude` (branch `claude/project-thread-lvyxf2`, commit 3da4a4ef, another thread of this project). Its ring amplitude `-V(q) / (d + d')`, with `d` and `d'` the energies of the two electrons' lifts, gives the pair factor, backflow and the first sum as its orders 0, 1 and 2, and the strongest class of lifts above as what these orders leave out: -2.66 with no fitted number, against about -3 here.

## Training: soft spin waves, and Newton steps

At low density these states have very soft motions, and ordinary training hardly moves them. A change with excitation energy `D` relaxes over `1 / (time step x D)` steps of stochastic reconfiguration. At rs 30 the softest changes cost 0.8 (42 electrons) to 1.0 (26 electrons) of the lowest kinetic energy of a single wave, about 1.3e-4 and 2.7e-4 Ha per cell, so they need hundreds of steps. `train/what.py` shows what they are: at 42 electrons the longest waves of the spin density explain 96% of the softest change, the next shell of spin waves 92% of the second.

After 120 steps the spin structure was still wrong, although the energy looked converged (42 electrons, rs 30, `train/waves.py`):

| `(k L / 2 pi)^2` | 1 | 2 | 4 | 5 | 8 | 9 | 10 | 13 | 16 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| spin structure factor, ordinary training | 1.22 | 1.59 | 1.06 | 0.97 | 0.83 | 0.87 | 0.86 | 0.89 | 0.94 |
| the same, Newton steps | 0.34 | 0.51 | 0.79 | 0.87 | 1.14 | 1.26 | 1.08 | 1.20 | 1.15 |

The first state has long ferromagnetic fluctuations, the second suppresses them and has a broad peak near `k = 1.6 / rs`, which is short-ranged antiferromagnetic order. The density structure factor is the same in both within 2%. So spin correlations read off a state say little unless these directions have converged. `<S^2>`, zero in the exact state, shows the same thing (`train/spin.py`): 9.1 before and 0.2 after at 42 electrons. At 26 electrons it goes from 6.9 to 2.6 at rs 30, from 4.7 to 1.7 at rs 20 and from 1.1 to 0.5 at rs 10. Wrong total spin by itself costs only about 0.7 per electron for each unit of `<S^2>` (`train/project.py`, 26 electrons, rs 30), a third of what the new steps gain there.

`train/newton.py` scales the step in every direction by the curvature of the energy. For a change `log|psi| -> log|psi| + sum c_i O_i` the energy is `E - 2 F.c + c.D.c`, with the force `F = -<(O - <O>) E_L>` and `D = <O (H - E) O>`. `D` comes almost free from one more move of every walker: a walk of time `t` that keeps `|psi|^2` forgets a change as `exp(-energy x t)`, so `D = <dO dO'> / (2 t)` for slow changes, and never more than `2 <O O'> / t`. Three things keep it stable:

For a start that is wrong where two electrons are close use `--window 50 --tame 4 --damp 0.03 --adapt 0.1`: the default counts energies only up to 5 mean deviations and so hides such errors (see `research/spin-pure-pair-motion`).

- A second move of a hundredth of the time shows the fast, short-ranged changes, which the long one cannot tell from `1 / t`. Without it the rule overshoots at rs 10.
- `O` and the local energy diverge at the zeros of the state. The walkers sample `|psi|^2 (1 + b |grad ln|psi||^2)`, which does not vanish there, and are weighted back, so no single walker rules a step.
- Overlaps, curvatures and forces are averaged over past steps, the force moved along by `D` after each step. When the spread of the energy jumps, training goes back five steps and goes on with smaller ones.

| cell | ordinary training | Newton steps | `<S^2>` before, after |
| --- | --- | --- | --- |
| 42 electrons, rs 30 | -31976.9 ± 0.3 | -31993.8 ± 0.3 | 9.1, 0.2 |
| 26 electrons, rs 30 | -32006.4 ± 0.3 | -32015.1 ± 0.2 | 6.9, 2.6 |
| 26 electrons, rs 20 | -46445.4 ± 0.6 | -46455.2 ± 0.3 | 4.7, 1.7 |
| 26 electrons, rs 10 | -85728.8 ± 1.5 | -85735.7 ± 0.8 | 1.1, 0.5 |

`train/remain.py` measures how far a state is from the minimum over its own numbers, `train/modes.py` which numbers make its soft changes, `train/direct.py` the energies of several training files.

## Cells with all spins alike

Both sums belong to opposite spins and are left out. What remains is N-09's form with one determinant.

A warning about our own checks: they move the electrons along a drift, and with such moves 1 random start in 500 (21 electrons, rs 20) stays in a tight cluster of three electrons, where the drift changes too fast. With plain moves of all electrons, as in the official sampler, none of 8,192 stays. A term against such clusters was tried and is not needed.

## Crystals

At low density the cells with a fitting number of electrons are crystals, and a determinant of plane waves is a poor start for them. The same state holds a crystal when the plane waves of the determinant become orbitals around lattice sites `R_j`:

    phi_j(y) = exp( k0 (cos a - 1) + k1 (cos b - 1) + k2 sin a sin b ),    (a, b) = 2 pi / L (y - R_j)

Three trained numbers `gk` give their width and direction. For small `k` the orbitals span the longest plane waves, which is the liquid again, so one family holds both phases. `U`, the moved coordinates and the three-electron features stay as they are.

**The lattice moves with the electrons.** A pinned lattice costs the kinetic energy of the common motion, `alpha / (N rs^2)` per electron for orbitals `exp(-alpha d^2)`: 1.3 at 69 electrons, rs 75. Here `y = X - s(x)`, and the shift `s` is read from the phases of two of the crystal's own density waves, `rho_G = sum_i exp(i G.x_i)`: `s = sum_G arg(rho_G) p_G / (2 pi)`, with `p_G` the lattice vectors dual to the two `G`. Shifting all electrons shifts the lattice, so the total momentum is zero without averaging over shifts. The phases know the place of the lattice to 0.03 rs per component at 69 electrons, rs 75.

**A trap: the sign.** A phase is only known up to 2 pi, and when it wraps the lattice jumps by a lattice vector. That exchanges sites. With an odd number of sites per determinant the exchange is always even. With an even number it is odd for some lattice vectors, and the state would jump in sign, an energy that no local measurement shows. `momentum()` in `train/crystal.py` finds the half reciprocal vector `K` that belongs to such a crystal.

**Extra electrons.** 57 electrons fit 56 sites and one more electron. That one gets the wave `sin K.(y - R)`, with `K` from the rule above: it changes sign together with the determinant, so the state is smooth, and it vanishes on the rows of sites, so the electron moves between them. It is also what the closed shell of 57 plane waves leaves over when 56 of them become sites. A constant orbital instead, which breaks the rule, gave 29 more per electron before training (rs 75).

**Which lattice.** `python train/crystal.py` prints, for each cell, the best lattices that fit a square with periodic edges, by their Ewald energy plus the zero-point energy of their vibrations in that cell. Lattices with an unstable vibration are left out. With both spins up and down sit in alternating rows, and the density waves that fix the shift count the down spins with the sign that fits (`stripes()`).

## Results so far

Averages over the last steps of training unless stated.

| cell | iterated backflow | + first sum | + lifts | floor of ordinary backflow zeros |
| --- | --- | --- | --- | --- |
| 26 electrons, rs 10 | -85649 ± 4 | -85680 ± 1.5 | -85729 ± 2.3 | -85653 ± 5 |
| 26 electrons, rs 20 | | -46423 ± 1 | -46444 ± 0.7 | -46428.2 ± 1.6 |

On 10,240 shared samples (`train/compare.py`) the first sum lowered the energy at rs 10 by 33.6 ± 5.0.

Full runs with the official sampler, gates and statistics, two per cell (128 chains, 65,536 samples each):

| cell | energy | after ordinary training | listed | best open entry of others |
| --- | --- | --- | --- | --- |
| 26 electrons, rs 10 | -85737.8 ± 1.2 | -85728.8 ± 1.5 | -85336.2 | -85510.7 ± 18.4 |
| 26 electrons, rs 20 | -46454.9 ± 0.5 | -46445.4 ± 0.6 | -46234.3 | -46346.0 ± 9.0 |
| 26 electrons, rs 30 | -32015.0 ± 0.3 | -32006.4 ± 0.3 | -31849.9 | |
| 42 electrons, rs 30 | -31993.7 ± 0.2 | -31976.9 ± 0.3 (own sampling) | -31840.9 | -31923.5 ± 5.0 |

Carried from the 42-electron state at rs 30 to other sizes at the same density, without any training (own sampling, `train/carry.py`):

| cell | with the list of lifts | with the rule for all lifts | best open entry |
| --- | --- | --- | --- |
| 58 electrons | -31964.9 ± 0.8 | -31966.6 ± 0.7 | -31846.4 |
| 114 electrons | -31945.6 ± 0.7 | -31953.3 ± 0.7 | -31893.8 ± 0.4 |

## How far from the exact energy

26 electrons, rs 10, own projection runs from the trained state:

- With its zeros held fixed the energy falls by 18 ± 3, to -85743 ± 2. That part sits in the positive factor.
- With the zeros released it falls by another 3 ± 6 within the time the signal lasts.

So the state is about 20 ± 10 above the exact energy, 0.07% of the correlation energy. What a further term of the positive factor would gain, by linear response on the state's own samples:

| term | gain |
| --- | --- |
| waves of the spin density, 5 numbers (now in the state) | 2.1 ± 0.4 |
| 891 three-electron terms | 2.4 ± 0.5 |
| functions of the electrons' velocities | 1.1 ± 0.4 |
| bend of the state across its own zeros | 2.3 ± 0.4 |
| the state's own local energy, one number | 8.1 ± 0.6 |

The last one costs a second evaluation of the local energy for every value of the state. It is what is left when the energies of the determinants and of the positive factor cancel, so it depends on all electrons at once.

What gained little or nothing on top: the first sum for equal spins, its third order, lifts of equal spins, and the sum over pairs replaced by an exponential-like function of itself.

Two collisions at once, half of the squared lifts with all exchanges, gain little too: 0.1 ± 0.1 at 26 electrons and 0.2 ± 0.1 at 42 electrons, rs 30 (`train/two_collisions.py`). That is not obvious. The bracket is `1 +` a sum over pairs, so for independent pairs it would miss the second order and lose `s^2 / (1 + s^2)` of its gain, with `s` its relative spread (`train/spread.py`): 17% at 42 electrons, several µHa, and more in larger cells. After training the other numbers of the state hold most of that order.

## Running it

CPU only. `train/cell.py` takes a trained state of any cell and does the rest: carry, train, look for trapped electrons, two full runs with the official verifier's sampler, gates and statistics.

    VERIFIER=<folder with op_verify.py> python train/cell.py 42 21 10 <26-electron training file> <work folder> <instance.json> --iters 40 --python <interpreter>

`--python` names the interpreter of the full runs. It needs the package versions the verifier asks for (jax 0.8.3 for v1.14.3); training also runs on newer ones.

A step takes about 2 s at 26 electrons on 4 cores with the compiled engine, 15 s without, and grows roughly like the square of the electron number. Needs jax, numpy, scipy and g++, and AVX-512 for the engine (without it the JAX functions take over). `train/test_model.py` checks the hand-written Laplacian and the three versions of the state against each other, `train/test_engine.py` the engine against them.

- `train/model.py`: the state and its Laplacian. `train/vmc.py`: stochastic reconfiguration, resumes from its output file.
- `train/engine.py`, `train/engine.cpp`: the state compiled, in single precision for training and in double for the full runs. `wave.hpp` moves 16 (or 8) walkers at a time and gives log|psi|, its gradient and its derivatives over all numbers. `energy.hpp` and `bracket.hpp` give the local energy, in double precision within 1e-14 Ha of the verifier's. A full run repeated with it had the same positions to the last bit in all blocks. The loops up to the determinants in `energy.hpp` follow `ibf.cpp` of the thread that wrote `research/record-book` (branch `claude/project-thread-lvyxf2`).
- `train/crystal.py`: the lattices that fit a cell, and the start of a crystal (`train/cell.py ... --crystal SITES`).
- `train/carry.py`: from one size and density to another. `train/compare.py`: several states on shared samples.
- **Part of total spin 0** (`spin0`, for N_up = N_dn): with this number c the state is (1 - c S^2) psi, with S^2 psi = N/2 psi minus the sum over all exchanges of an up and a down electron. c = 1/7 takes the parts of total spin 2 (and most of 1) out of a trained state. At 26 electrons, rs 10, 10% of our state has spin 2 (<S^2> = 0.593 ± 0.037 on 65,536 samples), and without it the energy is 14.8 ± 1.3 lower, no training needed; at 42 electrons 8 to 12 at rs 10 and 5, at rs 20 and 30 nothing. It costs (N/2)^2 + 1 states for each value. `train/score_fast.py` runs it with the compiled engine: single precision for the moves, double precision for energies (single precision is wrong by up to 700 per walker at exchanged places).
- `train/pocket.py`, `train/crowd.py`: random starts and tight clusters. `train/score_fast.py`, `train/comb.py`: the full runs and their combination. `train/psi.cpp`, `train/cpsi.py`: compiled log|psi| for processors without AVX-512.
- `state.py`: what the verifier loads.

A trap worth knowing in single precision: the tails of the Gaussians fall below the smallest normal number, and a processor handles such numbers about 100 times slower. The engine tells it to count them as zero, which made the state 6 times faster at 114 electrons.

The rest, apart from the two new sums, `compare.py`, `cell.py`, `rule.py` and the tests, is N-09's code, made independent of the cell size.
