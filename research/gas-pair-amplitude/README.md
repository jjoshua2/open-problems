# The pair amplitude of the electron gas, term by term

Which ingredient does a trial state of the electron gas lack most? The random-phase (ring) theory answers it with no fitted number, a trained
state for the 3D gas tests the answer, and the state gives the lowest variational energies so far in the dense 3D cells. Made by Claude (AI), not checked by a person.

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

Published states of 54 electrons ([López Ríos and others 2006](https://arxiv.org/abs/0801.0518), variational energies against our estimates of the exact ones) leave 6.9(4), 4.7(1), 4.0(1) and 3.4(1)% with J
at rs 1, 5, 10 and 20, and 1.9(4), 1.2(1), 1.1(1) and 1.1(1)% with J+B. So the theory is right for J at all these densities. With backflow the published states leave 0.3 to 0.6% more than the theory's best, and
relative to it the gap grows as the gas gets thinner.

The ring sum knows nothing of short distances. What two electrons of unlike spin do there appears as **lifts over the Fermi surface** (the idea of
the thread "Plan new physics for new records"): k, l to K, L with K + L = k + l, one number per class of lifts.

## The state

    psi = exp(U) det_up det_dn (1 + P)
    U: contact terms, pair functions, three-electron terms (squares of neighbour sums)
    orbital k of electron i: exp(i k.X_i - k.Z_i.k)      X_i: backflow (B), Z_i: tensor of second order (S)
    P: correlated motion of all pairs (T) + lifts (L)

Every ingredient has its own numbers for like and unlike spins and one number per star of reciprocal vectors. 14 electrons need 176 numbers.

**The three-electron terms need a cap in large cells.** In a crowd of M electrons their sum grows like M³, while the repulsion in the pair functions grows like M². From about 100 electrons on (102 and 114 at rs 2)
the state then has a second region of large weight, with all electrons in a small part of the cell. Ordinary sampling never goes there, so the energy looks fine, but the state is worthless. `engine/crowd` finds such
regions: it starts with all electrons in a small box. The remedy is to let the sum U3 enter as c N tanh(U3 / (c N)) with c = 0.2 (a line `3c 0 0 0.2` in the state file). In normal positions U3 / N is
0.002 at rs 1, 0.02 at rs 5 and 0.05 at rs 20, so the cap changes nothing there, and every crowd dissolves. The entries with up to 54 electrons pass the test without it. Other threads of this project
met the same M³ growth in 2D earlier and capped the square of the backflow displacement (hub, `library/formulas/capped-displacement-square.md`).

## Results

Ha per electron, own sampling, error of the last digits in brackets. "Missing" is the share of the correlation energy. The exact energies come from
coupled cluster and full configuration interaction (`../record-book/gas3d`; 14 electrons at rs 2 and 5: [Luo and Alavi 2018](https://arxiv.org/abs/1712.07524), Table 1).

| cell | state with all terms | exact | missing, % | best listed state, missing, % |
|---|---:|---:|---:|---:|
| 14 electrons, rs 0.5 | 3.412439(19) | 3.412404(13) | 0.08(5) | 0.66 |
| 14 electrons, rs 0.8 | 1.068887(12) | 1.068858(24) | 0.07(7) | 5.2 |
| 14 electrons, rs 0.9 | 0.773619(11) | 0.773570(28) | 0.13(8) | 4.8 |
| 14 electrons, rs 1 | 0.568644(11) | 0.568600(15) | 0.12(5) | 0.66 |
| 14 electrons, rs 2 | -0.008543(5) | -0.008675(21) | 0.42(7) | |
| 14 electrons, rs 5 | -0.079932(3) | -0.080025(21) | 0.42(10) | 0.74 |
| 14 electrons, rs 5, trained again with three-electron motion (`states/sc14_rs5_motion.txt`) | -0.0799665(43) | -0.080025(21) | 0.27(10) | 0.74 |
| 14 electrons, rs 10 | -0.0552549(18) | about -0.05535 (size formula) | about 0.6 | 0.9 |
| 14 electrons, rs 10, trained again with three-electron motion (`states/sc14_rs10_motion.txt`) | -0.0552785(32) | about -0.05535 (size formula) | about 0.5 | 0.9 |
| 14 electrons, rs 15 | -0.0409278(15) | about -0.04100 (size formula) | about 0.7 | 1.2 |
| 38 electrons, rs 0.5 (from theory, nothing trained) | 3.207209(45) | 3.20713(10) | 0.2(2) | 4.7 |
| 38 electrons, rs 1 | 0.524653(28) | 0.52448(21) | 0.4(5) | 3.4 |
| 38 electrons, rs 2 | -0.016149(9) | -0.01632(38) | 0.5(1.1) | 2.8 |
| 7 electrons, all spins alike, rs 1 | 1.1203491(19) | 1.1203461(5) | 0.03(2) | 0.10 |
| 19 electrons, all spins alike, rs 5 (with three-electron motion) | -0.0672770(29) | about -0.06734 (size formula) | about 0.6 | 0.9 |
| 19 electrons, all spins alike, rs 10 (with three-electron motion) | -0.0528718(12) | about -0.05292 (size formula) | about 0.6 | 0.7 |

Larger cells have no exact energy. 54 electrons in the fcc cell at rs 2 (theory and one step in 40 numbers): **0.002637(28)**, against a published fixed-node energy of 0.00426(2)
([arXiv:1001.5002](https://arxiv.org/abs/1001.5002)). States of 102 electrons (fcc) at rs 2 and of 114 electrons at rs 0.5, 1 and 2 are made from theory, the law below and the cap, without any
sample of these cells. In the verifier 102 electrons give -0.000827(44), against a published 0.00081(2). That run had only 4,096 samples and failed its convergence test (R-hat 1.10, at most 1.05 allowed). Two
tests gave a warning for the same reason, the rest passed. A run of 16,384 samples passed at 54 electrons, so take at least that many. The 114-electron states have no verifier energy yet.

The verifier's own full runs (65,536 samples) of nine of these states agree: 3.412518(62), 1.068946(33), 0.773618(30), 0.568681(30), -0.008563(14) and -0.079931(8) at 14 electrons (rs 0.5, 0.8, 0.9, 1, 2, 5) and
3.207186(47), 0.524650(25) and -0.016158(14) at 38 (rs 0.5, 1, 2). They are entries upstream (pull requests 337 to 342 and 350 to 352).

Three more passed the full run: 14 electrons at rs 10, -0.055254(4), and at rs 15, -0.040929(3), and 54 electrons (fcc) at rs 2, 0.002657(26). At rs 10 the energy is 41 µHa below the best listed variational value and 36
below the listed fixed-node value (-0.0552180(5), [arXiv:2202.04622](https://arxiv.org/abs/2202.04622)): the zeros of this state are better than those of that calculation. Every number
of a state goes like rs^0.7: the start at rs 10 was the state at rs 9 of `../pair-amplitude-14` times (10/9)^0.7, the start at rs 15 the state at rs 10 times 1.5^0.7. Six Newton steps then gave 1.2(2) µHa per electron at rs 10 and
about 5 to 10 at rs 15, so the scaling rule does nearly all of the work.

At 14 electrons and rs 2 the energies of our states against their variances point to about -0.00860, but coupled cluster (-0.00868(3)) and the FCIQMC value in the table agree with each other. So a straight line
from energy and variance does not end at the exact energy there.

What each ingredient takes away, 14 electrons at rs 1:

| state | energy | missing, % | ring theory, % |
|---|---:|---:|---:|
| J | 0.5718 to 0.5722 | about 9 | 9.2 |
| J+B | 0.569146(65) | 1.44(17) | 1.28 |
| J+B+T | 0.568762(46) | 0.43(12) | 0.35 |
| J+B+T+S and three-electron terms | 0.568734(11) | 0.35(5) | 0.18 |
| the same and lifts | **0.568644(11)** | **0.12(5)** | not covered |

7 electrons, all spins alike, rs 1: J+B leaves 1.4(5)% (ring theory 1.42%), all pair terms 0.05(4)% (0.18%).

## The state from theory alone

`theory/derive.py` writes every number of the state from theory: nothing is trained and no number is fitted to an energy. It takes 4 seconds for 14
electrons and 25 for 54.

    python3 theory/derive.py sc 7 7 1 state.txt 24 6 4 3

1. **Ring sum with exchange** (`solve`): the amplitude T(q; k, l) for every pair of excitations of the cell. The Coulomb force is unscreened in the direct
   terms and statically screened in the exchange terms and in the self-energy.
2. **Short distances** (`repel`): two electrons repel each other, so u(q) q² = -(V - W) with W = |grad u|², each u times the structure factor. T shrinks by 1 - W/V.
3. **The way back** (`exponent`): pair terms in an exponent also take excitations back. An electron that got -q from one partner can take +q from the next
   one, and it still moves with the k of its orbital. So the state needs a larger amplitude A. For a pair function alone this is the known relation
   1/S = 1/S0 - 2u.
4. **Unlike spins:** the polynomial u + y(x+x') - s(x²+x'²) + t x x' is fitted to A(q; k, l) over the pairs that no lift covers, with the energy as weight. The lifts
   carry the rest. In small cells the longest waves have too few different pairs to fix the four numbers one by one (54 electrons: all pairs of the longest wave have the same energy).
   Then the smallest y, s and t are taken, so that the pair function holds what it can. The pairs do not notice, but three electrons do: with the smallest u, y, s and t instead, one three-electron
   number came out as 1.33 instead of 0.23, and the energy of 54 electrons at rs 5 was 34(5) µHa per electron higher.
5. **Like spins:** only the antisymmetric part A(q) - A(q'), q' = L - k, exists, so every function that is the same for q and q' can be added. The energy as weight picks
   the smooth solution: hardly any backflow and half of the pair function. That is why trained states show so little backflow between like spins. From rs 5 on the amplitude
   that unlike spins have after projection is the better one to take the difference of ("The spin rule").
6. **Three-electron terms** (`three.py`): an electron gets G and G' from two others. Perturbation theory gives this triple excitation the product of two pair amplitudes times
   1 - G.G'/E3, with E3 the energy of the three excited electrons, and the exponent gives the product alone. `Triples` fits the term -v cos(G,G') + a of the
   state to the missing part over random triples of the cell, with exchange and occupied orbitals; the uniform-limit formula carries the numbers from small
   rs to the rs of the state. The pair terms make room for what the new terms do to two electrons (`room`).

| cell | from theory, nothing trained | trained | best listed | exact |
|---|---:|---:|---:|---:|
| 14 electrons, rs 1 | 0.568681(16) | 0.568644(11) | 0.568851(1) | 0.568600(15) |
| 38 electrons, rs 0.5 | **3.207209(45)** | | 3.209426(140) | 3.20713(10) |
| 38 electrons, rs 1 | 0.524694(24) | 0.524673(22) | 0.525931(40) | 0.52448(21) |
| 7 electrons, all spins alike, rs 1 | 1.1203616(19) | 1.1203491(19) | 1.1203575(35) | 1.1203461(5) |
| 14 electrons, rs 0.5 | 3.41248(8) | 3.412439(19) | 3.412684(4) | 3.412404(13) |
| 14 electrons, rs 5 | -0.079849(14) | -0.079932(3) | -0.079863 | -0.080025(21) |
| 54 electrons, rs 1 | **0.529511(41)** | | 0.52973(10) | about 0.52934(17) |
| 54 electrons, rs 5 | -0.079013(15), with the spin rule, the law and three-electron motion (below) **-0.0791400(64)**, verifier | | -0.079090(2) | about -0.07919(2) |
| 114 electrons, rs 5, with the spin rule, the law and three-electron motion (below) | -0.07599(4) | | -0.074335(15), open entry -0.0758346(25) | about -0.07600(4) |
| 114 electrons, rs 1, without lifts and three-electron terms | **0.599091(84)** | | 0.60395(25) | about 0.59877(6) |

"About" marks our estimates (`../record-book/targets.csv`). At 54 electrons and rs 1 two methods that give no upper bound end above our variational energy: 0.529670(20) from auxiliary fields and
0.529726(37) from transcorrelated FCIQMC. The listed value at 114 electrons is a Slater-Jastrow energy of 1998; auxiliary fields give 0.59877(6) there. The best earlier states
without training at 54 electrons gave 0.53015(10) at rs 1 and -0.078865(5) at rs 5 (Holzmann, Ceperley, Pierleoni and Esler 2003, Table II). At rs 5 training is worth 84(14) µHa per electron
for 14 electrons and the listed neural network at 54 lies 78(15) below the state from theory: the ring sum is a theory of the dense gas.

At 38 and 7 electrons the energies in the first column are the trained energy plus the difference of the two states on the same samples (`line`), 20(10) and 12.5(3) µHa per electron. All others are measured
directly. The same difference shows what each step is worth at 14 electrons and rs 1:

| state from theory | above the trained state, µHa per electron |
|---|---:|
| all steps | 39(7) |
| no room made for the three-electron terms | 67(11) |
| without step 2, short distances | 147(18) |
| without exchange in step 1 | 333(17) |
| without step 3, the way back | 596(25) |

The second-order terms between like spins, T and S, are worth 47(2) µHa per electron there (42(2) for T alone), although like spins show hardly any backflow: only the part of the
amplitude that changes sign with q and q' counts, and its first term is of second order.

**What the pair terms still lack** (`theory/left.py`): the energy of the part of the amplitude that they cannot hold, rs 1, µHa per electron.

| electrons | waves with T and S, energy of the lifts | unlike spins | like spins | wider ranges | unlike spins | like spins |
|---:|---|---:|---:|---|---:|---:|
| 14 | q² up to 6, D up to 4 | 13 | 1 | 24 and 8 | 1 | 1 |
| 38 | 9 and 4 | 64 | 4 | 36 and 8 | 5 | 4 |
| 54 | 12 and 4 | 81 | 9 | 30 and 8 | 12 | 9 |
| 114 | 20 and 4 | 140 | 36 | 40 and 8 | 45 | 36 |

q² is in units of (2 pi / L)², D in half of that. With wider ranges the state holds nearly the whole pair amplitude of the theory. At 38 electrons the wider state is 36(11) µHa per electron lower than the
narrow one (`line`), which puts it at the level of the trained narrow state. From 114 electrons on lifts up to D = 14 pay again: 45 becomes 16 there, and 5 with D = 20. What stays is the
low-energy part of like spins, for which the state has no lifts. The second-order terms of like spins need only waves with q² up to 3.5 kF² (`like=`), beyond that they change nothing.

`theory/check_trained.py` compares the state with trained ones, pair by pair. At rs 1 the trained amplitudes are 0.98 to 1.00 times the theoretical ones at 14 electrons and 0.96 to 1.00 times at
38. The three-electron terms from theory give 17.6(1.1) of the 18.5(1.3) µHa per electron that the trained ones give at 14 electrons when the pair functions can adjust
(`engine/matrices`, `theory/three_gain.py`).

**The same from coupled-cluster equations** (`theory/cluster/`): the pair function goes into the exponent, exp(-U) H exp(U), and the distinguishable-cluster equations
([Kats and Manby 2013](https://arxiv.org/abs/1305.7451)) for the transformed Hamiltonian, as in [Liao and others 2021](https://arxiv.org/abs/2103.03176), give the pair amplitudes. This needs no sampling
and gives good energies: 0.56866 at 14 electrons, rs 1 (exact 0.568600(15)), -0.08002 at rs 5 (exact -0.080030(59)), 0.52478 at 38 electrons, rs 1. States made from its amplitudes
are no better than those of the ring theory: with the forces measured below their energies at 14 electrons come out 4(5) µHa per electron lower at rs 1, 27(9) higher at rs 2 and 126(14) higher
at rs 5. So all states here come from the ring theory.

**Known before:** the pair function from ring theory (Gaskell; Ceperley); backflow and three-electron functions without training in the infinite gas, from the same expansion of the amplitude in the energies of
the pairs ([Holzmann, Ceperley, Pierleoni and Esler 2003](https://arxiv.org/abs/cond-mat/0304165), Eqs. 34 to 38); pair amplitudes of the infinite gas in closed form at high density
([Porter 2021](https://arxiv.org/abs/2109.01493)); coupled-cluster amplitudes as the state of a Monte Carlo method in these cells, in momentum space ([Roggero, Mukherjee and Pederiva 2013](https://arxiv.org/abs/1304.1549)).
We found no source for the shares of the second-order terms T and S, for these terms and the lifts from theory, for step 3 beyond the pair function, for step 5 or for the exact triples of a cell in step 6.

## One law for what the theory misses

A state of 54 electrons has about 700 numbers. Training them one by one needs many samples, because every number costs noise. But the theory is wrong in a simple way: its numbers want to be
multiplied by smooth functions of the wave number. `collective/modes.py` writes about 40 such changes: U, Y, S and T for like and unlike spins times hat functions of ln q, the
lifts times hat functions of their energy, and "three", stronger three-electron terms while the pair terms make room, so that no pair amplitude changes. `engine/matrices` measures the force on
each of them. The curvature comes from the pair amplitudes (`collective/curvature.py`), without noise: a change dA of the amplitudes costs the sum of D dA² over all pairs, D being the
excitation energy. Its diagonal is scaled to the measured one (median over the cells of one density), and a share of 35% follows the sampled overlaps of the changes instead (`collective/step.py`).

Zaklama, Geier and Fu ([arXiv:2603.02346](https://arxiv.org/abs/2603.02346)) have the same aim for electrons in a two-dimensional trap: one neural network takes the coupling and the number of electrons as input and gives
states for values it was not trained on. Here the part that is carried from cell to cell is about 80 numbers that multiply a theory.

**These changes are nearly the same in cells of every size.** Each one is a + b sqrt(rs) (`collective/law.py`, `collective/law.txt`). The form of the growth is not settled: a + b ln(1 + rs) forecasts the
other cells as well, b sqrt(rs) alone nearly as well, a + b rs and a constant worse. Most shares go to zero in the dense limit, where the theory has to be exact; a few do not quite (lifts near 1.5 kF²/2: -0.29).
The longest wave of a cell needs numbers of its own, because it depends on the shape of the cell.

The test: fit the law to the cells of all other sizes, then forecast its gain in a cell that the fit has not seen, from the forces measured there. µHa per electron against the state from theory alone;
the last column is a step with the cell's own numbers, taken from one half of the walkers and judged on the other half. The rows with a star
use `law.txt` itself, on cells that were measured after it was made.

| cell | law alone | law, and best numbers for the longest wave | all numbers its own |
|---|---:|---:|---:|
| 14 electrons, rs 0.5 | 2(2) | -8 | -11 |
| 14 electrons, rs 1 | -5(1) | -10 | -14 |
| 14 electrons, rs 2 | -7(3) | -17 | -27 |
| 14 electrons, rs 5 | -15(5) | -56 | -70 |
| 14 electrons, rs 10 | -28(7) | -97 | -119 |
| 14 electrons, rs 20 | -59(11) | -153 | -183 |
| 26 electrons (bcc), rs 2 | -16(3) | -33 | -34 |
| 26 electrons (bcc), rs 5 | -29(5) | -75 | -79 |
| 26 electrons (bcc), rs 10 | -48(7) | -118 | -120 |
| 38 electrons, rs 1 | -5(2) | -6 | -7 |
| 38 electrons, rs 2 | -17(4) | -27 | -30 |
| 38 electrons, rs 5 | -56(10) | -81 | -86 |
| 54 electrons, rs 1 | -13(3) | -15 | -17 |
| 54 electrons, rs 5 | -51(11) | -55 | -53 |
| 26 electrons (bcc), rs 1 * | -10(2) | -14 | -14 |
| 38 electrons, rs 10 * | -104(16) | -150 | -146 |
| 54 electrons (fcc), rs 2 * | -33(7) | -36 | -40 |
| 114 electrons, rs 1 * | -22(7) | -42 | -13, few samples |

Measured directly (`engine/pairdiff`), the law from the other sizes gains -1(4), -7(2), -15(4) and -54(5) at 14 electrons and rs 2, 5, 10 and 20, somewhat less than the forecasts -7, -15, -28 and -59.
An earlier version of the law capped the curvature of all changes at 1.3 times the theory. For the shortest waves of like spins the measured curvature is 4 times the theory in all cells, so that change came out twice as
large as it should be, and the energy was 5.5(4) µHa per electron too high at 14 electrons and rs 5. An independent review (a second AI session) found it.

The larger the cell, the less its longest wave counts. Up to 26 electrons the law alone gives about a third of what the cell's own numbers give, from 38 electrons on most of it. Its largest shares, and those of the pair function for comparison:

| share by which the term changes | rs 1 | rs 2 | rs 5 | rs 10 |
|---|---:|---:|---:|---:|
| three-electron terms | 0.20 | 0.31 | 0.53 | 0.77 |
| lifts with an energy near 1.5 kF²/2 | 0.02 | 0.15 | 0.40 | 0.68 |
| T, unlike spins, q near kF | 0.24 | 0.32 | 0.47 | 0.63 |
| T, like spins, q near kF | -0.13 | -0.21 | -0.36 | -0.52 |
| S, unlike spins, q near kF | 0.15 | 0.22 | 0.36 | 0.52 |
| S, unlike spins, q from 1.6 kF up | -0.21 | -0.28 | -0.41 | -0.57 |
| Y, unlike spins, 0.85 kF | 0.09 | 0.15 | 0.26 | 0.39 |
| Y, unlike spins, 1.8 kF | -0.08 | -0.12 | -0.19 | -0.27 |
| pair function, unlike spins, 1.6 to 3 kF | -0.02 to 0.01 | -0.02 to 0.00 | -0.03 to 0.01 | -0.05 to 0.03 |

So the theory gets the pair function of unlike spins right, and it is the terms of higher order that need help. For the pairs as a whole, 54 electrons at rs 5: the amplitude of unlike spins has to
grow by 3% near 0.9 kF and to shrink by 4 to 6% between 1.6 and 2.7 kF, that of like spins has to grow by 4 to 8% between 0.5 and 1.9 kF and to shrink by 12 to 15% above 3.3 kF. At rs 1 all changes
up to 3.3 kF are about 3% or less. Numbers of like spins alone can change much more, their pair function near 4.5 kF by 28% at rs 1 and by 50% at rs 5, because only the part of the amplitude that changes
sign with q and q' counts.

    cd collective
    ./cell.sh sc 57 2 "97 40 14 12" sc114_rs2 0 law.txt         # state from theory with the law, no sample of this cell
    ./cell.sh sc 27 5 "59 30 8 7" sc54_rs5 3000 law.txt         # and one step from the forces in this cell, with the law as its centre

`engine/pairdiff` measures the difference of two states on the same samples, 3 to 12 µHa per electron in six to ten minutes on one core. It confirms the forecasts of steps with a cell's own numbers:

| cell | forecast | measured |
|---|---:|---:|
| 14 electrons, rs 5 | -68 | -63(3) |
| 54 electrons, rs 5 | -49 | -37(8) |
| 54 electrons (fcc), rs 2 | -34 | -37(12) |

At 14 electrons and rs 5 the step gives -0.079912(13), all 176 numbers trained give -0.079932(3), and the exact energy is -0.080025(21). So the 40 changes find 63 of the 176(25) µHa per electron that the theory
misses there, and training every number finds 20 more. The rest needs further terms.

States made this way: `states/fcc54_rs2.txt` (theory and one step, 0.002637(28)), `states/sc54_rs5.txt` (theory and one step, about -0.07910(2), at the level of the listed -0.079090(2)) and
`states/law/` (theory and law, nothing trained cell by cell; forces of 54 electrons at rs 1 and 5 are among those behind the law, the other cells it has never seen: 54 electrons in the cube at rs 0.5, 1, 2, 5 and 10, engine ranges `59 59 30 30 7 8`; 114 electrons at rs 0.5, 1 and 2, `97 97 40 40 12 14`; 102 electrons in the
fcc cell at rs 2, `90 90 40 40 11 10`; 66 electrons at rs 1 and 2, `67 67 34 34 8 10`). The files of 54 electrons in `states/theory/` come from the older
rule for the longest waves.

## The spin rule

From rs 5 on the state from theory misses more than the ring sum can explain. An exact sum rule shows where, and the cure needs no fitted number.

**The test.** For the exact state, the projected energy <sea|H|psi> / <sea|psi> is the energy itself, whatever the reference state. It is a sum over the waves, E_HF + sum over q of V(q)/2 (S_mix(q) - S0(q)), and
S_mix - S0 is the mean amplitude F(q; k, l) of the electron pairs that the state really has. So one run of samples tests a state wave by wave (`theory/projected.py`). Projected energy minus energy, µHa per electron:

| 14 electrons | rs 1 | rs 2 | rs 5 | rs 10 |
|---|---:|---:|---:|---:|
| from theory | -297(23) | -44(33) | 446(32) | 618(28) |
| from theory with the spin rule and the cut | | | **-61(44)** | **-93(33)** |
| trained | 26(19) | -20(27) | -26(22) | |

Trained states obey the sum rule although nobody told them to, and the rule below brings the untrained state close to it. In 2D the theory misses it by more: 1637(169), 2832(163) and 3140(191) at 18 electrons and rs 1, 2 and 5, that is 2% to 7% of the correlation energy.

**Where it comes from.** F is not the amplitude A that was put into the pair terms. When the pair terms act twice on the same two electrons, they add

    delta(q; k, l) = 1/(2N) sum over p of w(p) w(q - p) (1 - n(k+p) - n(K-p)) (1 - n(l-p) - n(L+p)),      K = k + q, L = l - q, n = 1 inside the Fermi sea

(`second_kicks`; w: mean amplitude of the allowed pairs). The brackets hold the exchange with the other electrons: a way through an occupied orbital drops out, one through two of them changes sign.
The first order is negative and delta positive, so at short distances they cancel. 14 electrons at rs 5, energy from the waves of each row, µHa per electron (`projected.py`):

| q/kF | unlike: theory asks | with second kicks | measured, theory | measured, trained | like: theory asks | measured, theory | with the rule | measured, trained |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.84 | -8173 | -7678 | -8845(128) | -8446(155) | -3511 | -3459(127) | -4208(242) | -3876(144) |
| 1.19 | -3331 | -2831 | -2898(81) | -3310(102) | -1448 | -1454(84) | -1635(128) | -1727(86) |
| 1.46 | -2292 | -2007 | -2457(72) | -2506(83) | 215 | 144(52) | 24(87) | 440(63) |
| 1.69 to 1.88 | -1983 | -1388 | -1232(66) | -1376(70) | 285 | 313(47) | 549(102) | 373(67) |
| 2.06 to 2.53 | -1417 | -736 | -657(67) | -607(74) | 309 | 425(66) | 337(80) | 383(51) |
| 2.66 to 3.15 | -607 | -139 | -204(50) | -109(64) | 102 | 93(41) | 132(48) | 76(33) |
| 3.37 to 4.13 | -276 | -9 | -59(40) | -93(38) | 24 | -39(34) | -20(45) | -5(31) |
| 4.21 to 5.33 | -169 | 10 | -6(34) | -59(39) | 9 | 53(31) | 55(35) | 19(28) |
| all | -18249 | -14777 | -16359(161) | -16506(226) | -4015 | -3924(110) | -4766(212) | -4317(127) |

So unlike spins really have less than half of the asked amplitude beyond 2 kF, before and after training. That does no harm: it is how two electrons avoid each other at short range.

**The rule.** Two electrons in a singlet that go from k, l to K, L can do so with q = K - k or with q' = L - k, and like spins have the amplitude F(q) - F(q') when unlike spins have F(q). The theory used A(q) - A(q').
At the longest waves q' is large, just where A is up to five times larger than F, and because both have the same sign too much was taken away: like spins moved too little there. So the like spins now get
the numbers that make F(q) - F(q'), their own second kicks counted: `derive.py ... spin=0,0` (`singlet`), or `spin=a,b` for only the waves above b kF.

**No exchange at large transfers.** Leaving the exchange terms out of the ring sum above 2 kF (`cut=1.5,2.2`: all of them below 1.5 kF, none above 2.2) helps as well, by itself and with the rule. We have no derivation for this
one. The place was chosen among a few on the same forces, so it is a choice, not a result.

Measured directly on the same samples (`engine/pairdiff`), µHa per electron against the old theory, nothing trained:

| | rule from 1.3 to 1.6 kF on | cut | rule at all q, and cut |
|---|---:|---:|---:|
| 14 electrons, rs 5 | -16.7(1.7) | -14.0(2.4) | **-22.9(2.7)** |
| 14 electrons, rs 10 | -41.5(1.6) | -60.6(2.3) | **-74.5(3.8)** |
| 26 electrons (bcc), rs 5 | -25.4(4.0) | | **-32.0(4.4)** |
| 2D, 18 electrons, rs 1 / 2 / 5 | -66(14) / -147(15) / -172(15) | | |
| 2D, 26 electrons, rs 5 | -226(21) | | |

At rs 1 and 2 in 3D the forecast from the measured forces lies between +3 and -10 in all cells. In 2D the cut makes things worse at rs 1 and 2, and the rule is best from 1.3 to 1.6 kF on (`../gas-pair-amplitude-2d/NOTES.md`).

**The law on top of it.** The rule does what the law could not carry from cell to cell: the longest wave of a cell. `collective/law_spin.txt` is the law refitted after the rule and the cut (17 cells, forces in `collective/data`,
`law.py fit data "$(cat data/cells.txt)" law_spin.txt 10 rule`). Forecast in cells of a size that the fit has not seen, µHa per electron against the old theory:

| electrons | rs | old law | rule, cut and new law | the same with best numbers for the longest wave |
|---|---:|---:|---:|---:|
| 14 | 0.5 | 2 | 2 | -9 |
| 14 | 1 | -5 | -3 | -10 |
| 14 | 2 | -8 | -3 | -15 |
| 14 | 5 | -17 | -26 | -49 |
| 14 | 10 | -30 | -71 | -103 |
| 14 | 20 | -61 | -162 | -186 |
| 26 (bcc) | 1 | -10 | -11 | -14 |
| 26 (bcc) | 2 | -17 | -23 | -34 |
| 26 (bcc) | 5 | -30 | -64 | -81 |
| 26 (bcc) | 10 | -52 | -116 | -135 |
| 38 | 1 | -6 | -6 | -8 |
| 38 | 2 | -20 | -20 | -28 |
| 38 | 5 | -63 | -71 | -83 |
| 38 | 10 | -96 | -125 | -152 |
| 54 | 1 | -14 | -15 | -16 |
| 54 | 5 | -50 | -50 | -51 |
| 54 (fcc) | 2 | -33 | -31 | -36 |

Measured directly, both laws from the cells of other sizes only: rule and new law are below theory and old law by 55.6(4.5) at 14 electrons, rs 10, by 137.8(10.7) at rs 20, by 55.4(5.7) at 26 electrons, rs 10, and by
52.2(8.3) at 38 electrons, rs 10. At rs 1 and 2 the two are equal. `cell.sh` takes rule and cut by itself when it is given `law_spin.txt`.

**What did not work.** A full second-order theory, the Pauli ladder in place of the factor 1 - W/V, was worse at 14 electrons by 80, 223, 722 and 1822 at rs 1, 2, 5 and 10. Weaker crossed exchange inside the ring sum (2D),
stronger unlike spins at small q, and the rule with w = u S0 (the kicks then count the Pauli principle twice) all lost.

Exchange is where a next formula looked near. Stronger exchange in the shape of the amplitude, at the same mean per wave (screened exchange times 1.3 to 1.6, or with the local field that carries the spin), would take 23 and 34 µHa
more at 14 electrons and rs 5 and 10. But at 26 electrons it costs 12 and 20 at the same densities, and at 38 electrons 12 to 17 at rs 5. So this was the shell structure of 14 electrons, not a rule. No gain either: exchange self-energies off or halved, late screening, weaker
electron-hole attraction, second kicks that depend on the pair in the unlike amplitude. Judge a formula on several sizes, never on one.

**What is left.** After rule and law the measured forces give another 5 to 30 µHa per electron to the best numbers of the terms that the state has. Most of it sits in the lifts, then in the longest wave of the cells with 14 and 26 electrons. In
large cells at rs 10 this is not enough for new records: 66 electrons from theory and the new law, nothing trained, give -0.05391(2), our entry with trained numbers has -0.05394.

**Known before:** the relation between the amplitudes of like and unlike spins in a singlet is standard in closed-shell coupled cluster theory, the brackets 1 - n - n are those of Bethe-Goldstone and Galitskii, and separate numbers for
like and unlike spins are known to spoil the total spin a little ([Huang, Filippi and Umrigar 1998](https://cyrus.lassp.cornell.edu/node/427)). We found no source that uses the relation with the projected amplitude to write
the like-spin part of a gas state, nor one that uses the projected energy wave by wave to find what a gas state lacks.

## Three electrons: the next ingredient, and a formula for it

**What is missing.** All terms above move two electrons at a time. At rs 10 the largest thing that our trained states still lack is a motion of three: an electron has to follow neighbours that are themselves being
pushed aside. In the state this is a second round of the backflow,

    X_i  gets  sum over f, f' of r_ff' sum over j of H_ij^f (V_i^f' - V_j^f')      V_i^f = sum over j and G in f of g sin(G.r_ij) / N,   H_ij^f = sum over G in f of g g cos(G.r_ij) / N

(numbers `3r`; f, f': stars of waves, for like and unlike spins; g = G/|G|), a smaller term with the density of the neighbours (`3d`) and one of second order in the momentum (`3z`). They join the old three-electron terms
in the pair function (`3v`, `3a`).

**The formula, no fitted number.** Write the exact state as a sum over permutations of plane waves times exp(Phi). Let electron i get the momentum G from j and H from k. The pair terms of Phi alone leave
(grad_i phi_ij).(grad_i phi_ik) in the wave equation, and what cancels it is

    Phi3 = - F(k_i, k_j; G) F(k_i, k_k; H) G.H / E3

F is the amplitude of a pair that the state already has, like spins with their own numbers. E3 is the kinetic energy that the three electrons gain, plus what its charge adds to the energy of each wave,
sqrt(e^2 + 3 rs) - e with e = q^2/2S0. The same expression comes out when an orbital on the way is occupied, so the exchange needs no extra term. Its constant part gives `3v` and `3a`, its first order in the
momenta has exactly the form of `3r` and `3d`, the second order that of `3z`. `theory/motion.py` fits the numbers to it over random triples of the cell; they hold 94 to 95% of it.

**Two rules for its use.** The constant part and the motion belong together: either one alone changes the mean amplitude of the three electrons, and the motion alone looks nearly worthless. And a part of the new term
only repeats what the two-electron numbers do; it is taken out by overlaps of the state, for which no energy is needed.

**Checks.** Direct measurements on the same samples (`engine/pairdiff`), µHa per electron:

| cell | state before | energy change with the formula | forecast from sampled forces | strength that the forces ask for (formula: 1) |
|---|---|---:|---:|---:|
| 14 electrons, rs 10 | trained | **-16.4(0.7)** | -19(3) | 0.94 |
| the same, its trained three-electron terms kept | trained | **-17.5(0.8)** | -13(4) | 0.8 |
| 14 electrons, rs 15, trained terms kept | trained | **-13.4(0.7)** | -13(3) | 0.9 |
| 26 electrons (bcc), rs 1 | theory and law | **-15.1(1.6)** | sampled curvature too noisy | |
| 26 electrons (bcc), rs 2 | theory and law | **-36.4(2.7)** | sampled curvature too noisy | |
| 26 electrons (bcc), rs 5 | theory and law | **-54.4(4.5)** | -43(11) | 0.8 |
| 26 electrons (bcc), rs 10 | theory and law | **-31.8(1.8)** | -45(8) | 1.0 to 1.4 |
| 26 electrons (bcc), rs 20 | theory and law | **-30.5(4.0)** | -34(5) | 1.0 |
| 54 electrons, rs 5 | theory and law | **-52.9(8.3)** | -70(16) | 1.0 |
| 54 electrons, rs 10 | theory and law | not measured | -27(7) | 0.75 to 0.85 |
| 66 electrons, rs 10 | theory and law | -5.9(9.9) | -18 (-32 at strength 0.6) | 0.5 to 0.6, blurred |

The rows at 14 electrons are the clean ones. There the two-electron numbers are trained, so taking out what they already hold costs nothing. The other states have two-electron numbers from theory and the law, which are not at their
best: taking out the overlap moves them, and this step alone costs 56(6), 64(11) and 118(67) µHa per electron at 26, 54 and 66 electrons. That blurs strength and gain of the formula in large cells. So there the two-electron
numbers have to move together with it, see the next paragraph.

At 54 electrons the forces of 1,272 samples were also split. Waves shorter and longer than 0.85 kF ask for 0.8 to 1.0 of the formula, the constant part for 1.1(2), the motion for 0.70(7), and the second-order part `3z` for nothing (-0.1(3)).

**One correction for all sizes.** `collective/shared.py` lets the two-electron numbers of all cells move together: each kind of number gets a function of q/kF with three nodes, 24 numbers in all, fitted to the forces of several
cells at once, with the formula in place. Made from 26 and 54 electrons only and put into the 66-electron cell, which it had not seen, it lowers the energy there by **26.3(9.2)** µHa per electron with the formula, against 5.9(9.9) for
the formula alone. The forecast was 103(24): the step is too long there, the measured curvature is twice the one in the model (0.6 of the step should give about 50). At 54 electrons the correction from 26 and 66 is forecast to give 54 to 62, at 26 electrons
the one from 54 and 66 alone fails. So sizes help each other, but the few hundred samples of the two large cells are not enough to fix the law at rs 10.

**A trap.** Trained states can drift along directions that hardly change the energy. In our 14-electron state at rs 5 the numbers U of the first wave went from -0.91 and -1.10 (theory) to -1.49 and -0.72, with `3v` and `3a` near 0.9 where
theory has 0.02. The formula then reads wrong pair amplitudes and gains nothing: 17.7(8.7) higher. It needs numbers that still mean what theory says: a state from theory and law, or one trained from there with a few smooth changes. For trained
states use `motion.py modes ... all=1`, which keeps their three-electron terms and only adds what they can't do. Starting over at 14 electrons and rs 5 from theory, law and formula, with one step in smooth changes and
two in all numbers, gives **-0.0799665(43)**, 35 µHa per electron below the old state (-0.079932(3)). It misses 0.27(10)% of the correlation energy, the old one 0.42(10)%.

Free training finds the same thing. At 19 electrons with all spins alike and rs 5, 49 numbers `3r` that started from zero took the shape of the formula (correlation 0.98), and two damped steps with them and with
the lifts below gave -19.3(2.0). At 14 electrons and rs 10 all 375 numbers with the new terms, trained in two half steps, gave -14.0(0.8).

**54 electrons at rs 5 from shared numbers only** (`states/sc54_rs5_motion.txt`, engine ranges `59 59 30 30 12 8`). Theory, spin rule, `law_spin.txt` and the formula give -0.0791400(64) Ha per electron in two runs of the verifier (-0.07915(2) in our own sampling). The listed neural
network has -0.079090(2), the listed fixed-node energy is -0.079036(3). No number was fitted to this cell alone. The law was learned from 17 cells, and this one is among them, but that doesn't matter: a law from the cells of other sizes only is forecast to gain -53(13) µHa per electron
here, and the best numbers for this cell also -53. The formula took 800 samples of this cell for overlaps, no energies.

**114 electrons at rs 5, a size that the law has never seen** (`states/sc114_rs5_motion.txt`, engine ranges `97 97 40 40 20 14`). On the same 592 samples the formula lowers the state from theory, spin rule and law by 44(13) µHa per
electron. The energy with it is about -0.07599(4) Ha per electron, from 1,232 samples of our own. The best open entry has -0.0758346(25), the listed value is -0.074335(15), and our estimate of the exact energy is -0.07600(4). On 30
December two runs with the verifier's `evaluate()` (sampling loops in `engine/verifier-loops/`), 16,384 samples each, gave -0.0759666(87) and -0.0759283(88), 3.1 standard errors apart. A shorter third run gave -0.0759503(108). Mean of the first two: -0.0759475(62).

**54 electrons at rs 10 and 20**, theory, law and formula, nothing trained: the formula lowers the energy by 61(7) and 35(7) µHa per electron, but the states stay about 45 and 90 above the listed values.

**Trained Hubbard states** gain nothing from the formula. What they lack is a step with H: `theory/lattice/trained/`.

**What is left after it.** 14 electrons at rs 5 and 10, trained again with the formula (`states/sc14_rs5_motion.txt`, `states/sc14_rs10_motion.txt`), end 35 and 24 µHa per electron below the states before. The variance of the
local energy fell by about 40% at both densities. What further terms could still give there, in µHa per electron, read off from forces and free of the noise bias:

| further terms | rs 5 | rs 10 |
|---|---:|---:|
| every other function of three positions, all classes of waves G + H + K = 0 up to 6 stars (`theory/three_left.py`) | 1 | less than 0.5 |
| sideways motion of pairs: second-order terms with the part of the momentum across q | not measured | less than 0.5 |
| more waves in the second-order terms (`S`, `T`; `theory/wider.py`) | 1 | 0.5 |
| more waves in the three-electron terms, up to 12 stars | 5.5 | 1.6 |
| lifts of unlike spins to higher energies (`L` from 4 to 8) | 4.1 | 5.4 |
| lifts of like spins to higher energies (`M` from 4 to 8) | 0.1 | 0.6 |
| all of these together | 10 | 8 |
| two pairs that move at the same time: the next term P2 of the product behind 1 + P (`theory/rest/two_pairs.py`) | not measured | 1.0(0.2) |
| the right total spin: the spin-0 part of the finished state (`engine/spin`) | not measured | 3.2(0.5) |
| another weight c + 1 + P between the determinants and the pair motion (`theory/rest/weight.py`) | 4.5(3.9) | 0.0(0.3) |
| motion of four and more electrons, from the equation for all orders below (`theory/rest/four.py`) | not measured | 2.1(0.4) |
| more training of the numbers that the state has | 31 | 2 |

So at rs 5 the state isn't at its best yet, and most of what training could still give is in the lifts `L` together with the numbers of the pairs. A line through the old and the new state in the variance points to -0.080008(10) at rs 5,
where [Luo and Alavi](https://arxiv.org/abs/1712.07524) have -0.080025(21), and to -0.055314(8) at rs 10. The new states are about 45 and 35 above that. At rs 10 all rows of the table together come to about 14 of these 35. The rest is not in any term we could think of.
It may be spread over many small ones, or the estimate may be too low: a size formula for the exact energy differs from the line by 35 as well. So no single ingredient is missing any more at this size, and the formula
has more to give in larger cells that don't have it yet.

**All orders in one equation.** The pair terms and the formula are the first two orders of one theory. Write psi = exp(Phi) times plane waves. When the energies of several bonds simply add up, Phi solves
sum_i e(-i grad_i) Phi = -V + 1/2 sum_i (grad_i Phi)^2, and the solution is classical motion in imaginary time: the electrons move in the potential V(x, tau) = 1/N sum_{i<j} sum_G v(G) cos(G.x_ij) exp(-A(G) tau), v = -A F0,
come from rest in the far past and arrive at the given positions at tau = 0. The pair function is U = - int (V + x'^2 / 2) dtau, and the backflow coordinate is where the electron came from, X = x(infinity)
(`theory/rest/paths.py`). First order gives the pair function and the backflow of the state, second order the three-electron formula without G.H in E3. The energies per bond that the trained state has, A = -q F0 / y, are
11.8, 9.9, 8.6, 15.5, 12.8, 15.6 and 24.7 for the first seven stars of unlike spins at 14 electrons and rs 10, roughly q^2 plus twice the screening shift (10.5 to 23.6). With those, the change of ln psi is 1.00 from pairs, 0.23 from three electrons
and 0.07 from four and more (spread, six stars). The terms of four and more electrons have a clear force (ten standard errors) that asks for
0.72 to 0.79 of the strength that the theory gives them, so the equation is right about them too, but they are worth only 2.1(0.4) µHa per electron.

**Lifts of two like spins** (`M`) are the second new term. In a gas with all spins alike, pairs of electrons lifted over the Fermi surface together take about as much as the three-electron motion: 25(3) and 20(3) at
19 electrons and rs 5, forecast from forces. We have no rule for their size yet: what theory leaves for them is too small and has the wrong sign for some of the lowest pairs.

**What did not work.** The obvious guess for `3r`, the backflow of the backflow with the same strength (r = q y y'), gains only about 3 µHa per electron at 14 electrons and rs 10, and so does a version that puts the two
kicks in the right order in time. Without the constant part the formula gains 7(1) there.

**The same formula from coupled cluster theory.** In lowest order the amplitude for lifting three electrons is t3 = -[V(G) t(H) + V(H) t(G)] / D3, where t = -V/D2 is the pair amplitude and D2, D3 are the energies that two and three
electrons gain. Electron i takes up both momenta, so D3 = D2(G) + D2(H) + G.H and therefore t3 = t(G) t(H) [D2(G) + D2(H)] / D3 = t(G) t(H) - t(G) t(H) G.H / D3. The first part is the product that exp(U) contains already,
the second is the formula. So the amplitude itself is the known lowest-order triple excitation of quantum chemistry. New is its form as a second round of the backflow, with the pair amplitudes and the screened energies of the state itself.
In a finite gas triples are known to matter: at 14 electrons and rs 5, coupled cluster without them misses 16% of the correlation energy and with them 2% ([Neufeld and Thom 2017](https://arxiv.org/abs/1706.09923)).

**The same formula on a lattice.** The derivation only uses that the kinetic energy of electron i is not additive in the two momenta that it takes up. For any band energy eps(k) the factor G.H becomes
eps(k+G+H) + eps(k) - eps(k+G) - eps(k+H). On the square lattice with hopping t that is -2t times the sum over both axes of Re[exp(i k_a) (exp(i G_a) - 1) (exp(i H_a) - 1)]. We tested it on the Hubbard model, 16 sites (4x4) with 5 + 5 electrons,
where trial energies are full configuration sums and the pair states are optimized variationally (`theory/lattice`). The first state is a pair factor (densities at all distances) times the Fermi sea. In the second one the amplitudes of
all pairs of unlike spins are free as well, which is what backflow and lifts of pairs are for. Then the amplitudes of three electrons are set to what the formula makes of the state's own pairs:

| U/t | exact energy (t) | pair factor: above exact | the formula closes | pair factor and free pairs: above exact | the formula closes | at the best strength |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | -21.376951 | 0.0323 | 2.5% | 0.00064 | **72%** | 72% at 0.94 |
| 4 | -19.580938 | 0.1001 | 8.1% | 0.00631 | **61%** | 64% at 0.83 |
| 8 | -17.510367 | 0.2318 | 15% | 0.0335 | **29%** | 46% at 0.62 |

**Prediction and scoring.** The original test grouped pair coefficients by rounded amplitudes from the exact state. That allowed the answer to influence the basis. The revised `energy.py` uses only the eight square symmetries and exchange of the spin labels to construct 28 classes. It reads no checkpoint or target energy. The pair parameters use the trial Hamiltonian, and the triples coefficient stays at one. The best-strength column above is historical and excluded from scoring. An [independent binary64 implementation](https://github.com/jjoshua2/open-problems/tree/3fc4f585c80a5e330a2870c5ae908db4815f8623/research/blind-triples) froze trial energies before reference scoring and recovered 71.87%, 60.97% and 29.22% on these known controls. It improved 10 of 11 additional cases with free pairs. The 3×3 case with five up and five down at U/t=8 got worse. See the [research index](https://github.com/jjoshua2/open-problems/blob/research-index/research/blind-triples/README.md) for all cases.

**Separate diagnostic after scoring.** The exact triples themselves follow the formula made from the exact pairs with slope 0.99, 0.96 and
0.92 and correlation 0.998, 0.993 and 0.984 at U = 2, 4 and 8 (1,846 triples). The strength of the interaction in it is read off from the pairs (1.85, 3.4 and 5.7 in place of 2, 4 and 8). With the bare U it would be 20% too large at U = 4.

In a program with positions this is one more backflow term, cheap enough for large cells: orbital k at site r_i also gets phi_k(r_i + a) for the four neighbours a, times (t / 2 E3) [(sum_j d_a f_ij)² - sum_j (d_a f_ij)²],
f_ij: pair amplitude as a function of the distance to electron j of the other spin, d_a f: its change when electron i steps from r_i to r_i + a, E3: a mean energy of the three. Derived, not run. When f is only a contact term, this is a hop between two sites that both
hold an electron of the other spin.

**Known before.** A backflow of the backflow was used for two-dimensional helium-3 ([Taddei, Ruggeri, Moroni and Holzmann 2015](https://arxiv.org/abs/1501.02199)), and message-passing neural networks can learn such terms ([Pescia, Nys, Kim, Lovato and Carleo 2023](https://arxiv.org/abs/2305.07240)).
Analytic backflow and three-body functions for the electron gas come from [Holzmann, Ceperley, Pierleoni and Esler 2003](https://arxiv.org/abs/cond-mat/0304165), trained ones from
[Kwon, Ceperley and Martin 1998](https://arxiv.org/abs/cond-mat/9803092). We found no source for the closed form with the state's own pair amplitudes at finite momenta, for its measured strength of 1, or for the
need to use constant part and motion together.

    cd theory
    python3 motion.py modes sc 7 7 10 state.txt 6 modes.txt                                   # smooth two-electron changes, old three-electron terms, formula
    ../engine/matrices sc 7 7 10 24 24 6 6 6 4,4 state.txt dump 4000 @modes.txt 95 4          # overlaps and forces, 20 s
    python3 motion.py build dump modes.txt state.txt new.txt                                  # new state and its forecast
    ../engine/dump sc 7 7 10 24 24 6 6 6 4,4 state.txt 16000 1 samples.bin                    # samples for the tests of what is left; params.npz: the same state, packed
    python3 rest/two_pairs.py 10 params.npz samples.bin; python3 rest/four.py 10 state.txt params.npz samples.bin; python3 rest/weight.py sc 7 7 10 "24 24 6 6 6 4,4" state.txt samples.bin 2000
    cd lattice
    for u in 2 4 8; do python3 energy.py "$u"; done > trial.txt   # save predictions first
    python3 check_prediction.py                                  # optional regression with ED and loading blocked
    python3 ed.py 2 4 8 && python3 triples.py 4                   # optional reference analysis only

## Training

`engine/` is a C++ program with all derivatives in closed form, for sc, bcc and fcc cells (`make && ./test sc 7 7 1 4 4` checks them against finite
differences). Four things were needed to make Newton steps work with parameters that move the zeros of the state:

- **Curvature.** The usual form, half the mean of grad O_i . grad O_j, has no finite mean for such parameters, because O grows as 1/x next to a zero.
  Close to a zero `curv.hpp` uses the gradients of the derivatives of psi itself instead and joins the two forms smoothly, with the correction term.
- **Noise in the curvature.** With 164 parameters and 38 electrons the first steps raised the energy by 1 to 3 mHa. The gradient was right, but the measured
  curvature has noise, and a Newton step runs exactly where the noise makes the energy look flat: along the step the real curvature was three times
  the measured one (`line` measures the energy along a step). Now every step tests itself (`checked` in `curv.hpp`): the curvature is mixed with a model
  of it, K_ij = sqrt(e_i e_j) S_ij with e_i = K_ii / S_ii, and the share of the model and the length of the step are those that give the lowest energy
  when the step comes from one half of the walkers and gradient and curvature from the other half. The first step then lowered the energy by 0.82(16) mHa,
  0.61 forecast.
- **Sampling** from |psi| times a factor that stays finite on the zeros (`lg` in `wave.hpp`).
- **Noise in the gradient.** Each mode of the step is shrunk by its signal-to-noise ratio, measured with 16 independent blocks. A small ridge stops
  runaway combinations.

With the terms T and L the state is finite where a determinant vanishes, but formulas that divide by the determinant lose all digits within 1e-4 of
such a surface. `full` takes psi, H psi and the gradient from six points across it; the JAX state shifts the matrix by a unit rank-one term instead.

`gain` measures what a further ingredient would gain in one step, without noise bias, before anything is trained. `norm` measures how much weight
the linear factor (1 + P) carries: 0.2% at 14 electrons and rs 1, so its lack of size consistency costs nothing there. `crowd` starts chains with all
electrons in a small box and checks that no weight hides there. `pairdiff` gives the energy difference of two states on the same samples.

    cd engine && make
    python3 ../theory/derive.py sc 7 7 0.9 start.txt 24 6 4 3                                        # state from theory; or carry a trained one: scale.py ../states/sc14_rs1.txt 1 0.9 start.txt
    ./train_cell.sh "sc 7 7 0.9" "24 24 6 6 3 4" start.txt rs0.9 36000 400000                       # about 10 minutes on 4 cores
    ./energy sc 7 7 0.9 24 24 6 6 3 4 rs0.9.txt 400000 21
    ./crowd sc 7 7 0.9 24 24 6 6 3 4 rs0.9.txt

The state for the QMBL verifier is `../../qmbl-heg3d-pair-amplitude` (JAX). It gives the verifier its gradient and its Laplacian in closed form through a derivative rule. `check.py` compares
them with plain automatic differentiation of the same psi: they agree to 1e-14 of the largest value. With the ranges of the theory states on one core of a busy
machine a move takes 4 ms at 54 electrons and 16 at 114, a local energy 0.8 s at 114, and a full verifier run (65,536 samples, `--chunk-size 1`) 13 minutes at 14 electrons and two hours at 38. Since 21:25 UTC on 24 December
2026 the sum over like pairs is done direction by direction and the lifts are grouped by the symmetry of the cell: 1.6 times faster moves and 1.5 times faster local energies at 114 electrons, the same numbers to 1e-13.
Earlier entries use the older version at their own commits. Two things mattered: the XLA compiler computes cosines again for every use unless a matrix product stores them (`keep`), and it has no vector
version of sine and cosine (`cossin`). `pack.py` turns a parameter file into its checkpoint. `check.py` compares the state with the
engine and the rule with plain automatic differentiation.

    cd qmbl-heg3d-pair-amplitude
    python3 pack.py ../research/gas-pair-amplitude/states/sc14_rs1.txt sc14_rs1.npz 24 7
    python3 check.py sc 7 7 1 sc14_rs1.npz ../research/gas-pair-amplitude/states/sc14_rs1.txt 24,24,6,6,3,4
