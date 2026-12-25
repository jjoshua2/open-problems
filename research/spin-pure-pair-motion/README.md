# A pair-motion state that is blind to spin

Prepared by an AI system (Claude) for jjoshua2, not checked by a person. 2D electron gas, 13 + 13 electrons, rs 10. Energies are microhartree per electron.

**Result: it does not pay.** The state has total spin 0 to 12 digits and costs no more than the ordinary one, but its energy stops about 50 above our best state. Taking the spin-0 part out of the best state is the better way.

## Question

Our best state of this cell (`qmbl-heg2d-pair-motion`, -85738) uses different functions for pairs with equal and with opposite spins. So it is not an eigenstate of S^2: a tenth of it has total spin 2, and its spin-0 part alone lies at -85753.2 ± 2.5 (65,536 samples). That part is psi - S^2 psi / 7, a sum over 170 places at 26 electrons and N^2 / 4 + 1 in general, so it is dear in large cells. Can a state be a singlet from the start?

## The state

psi = exp(U) (1 + x) D_up(X) D_dn(X) is a singlet if everything that acts on the two determinants treats all electrons alike:

- U and the moves X of the electrons use one function for all pairs, the contact term of opposite spins included.
- Pairs are lifted over the Fermi surface by one law for all pairs. For equal spins this means the lift minus the lift with the two final waves exchanged. The table of lifts must be whole, from every occupied to every empty wave; otherwise S^2 psi / psi is 1e-3 instead of 1e-12.
- What pairs of total spin 1 feel beyond that is a sum over pairs, B(r) (1 - P) / 2 with P the exchange of the two electrons in the determinants. P is -1 for equal spins. B has two contact terms and ten smooth functions.

`spin_pure.patch` adds this to state, engine and trainer (`patch -p1` in the repository's root). `train/test_terms.py` compares the engine with automatic differentiation: largest errors 1e-13 (value), 3e-15 (gradient), 1e-14 (numbers), 1e-15 (Laplacian). `train/pure.py` turns a trained state into a start.

## Energies

| State | Numbers | Energy |
|---|---:|---:|
| best state, two kinds of pairs | 3,262 | -85737.8 ± 1.2 |
| its spin-0 part | 3,262 | -85753.2 ± 2.5 |
| blind to spin, start without training | 2,592 | about -85557 |
| the same after 18 steps | 2,592 | -85687 ± 2 |

How much is left for more training, from the linear response on 32,768 samples of the last state (fitted on all samples, which flatters; fitted on one half and judged on the other, the present numbers gain 2, and 7 with the joint motion):

| Numbers free to follow | Gain |
|---|---:|
| the present ones | 7 |
| and two electrons that move together, all pairs alike (`forecast_motion.py`) | 12 |

So the form ends near -85700. Our guess, not tested: what it lacks is the square and higher powers of the spin forces. Two kinds of pair functions in the exponent act on many pairs at once, B(r) (1 - P) / 2 only on one.

## What does not help either

Terms of this state added to the best state with its two kinds of pairs, all its 3,262 numbers free to follow (`forecast_terms.py`, 98,304 samples): equal-spin lifts 0.0 ± 0.1, spin forces 0.0 ± 0.1, the plain exchange term 0.0 ± 0.1, all together 0.0 ± 0.1. Exchange in the determinants is right only if the rest of the state is blind to spin.

## Two traps in training

- The start is wrong where two electrons are close (local energy 5,000 to 30,000 too low at 0.1 to 0.2 rs). `newton.py` counts energies only up to 5 mean deviations and gives walkers far off a high energy. That hides the error and made it worse. `--window 50` cures it.
- Directions that hardly change psi got steps as large as the numbers themselves, so psi did not follow the linear model and every step was cut to a tenth. `--damp 0.03` instead of 0.001 cured it: from -85557 to -85669 in five steps, against ten steps to -85640 followed by a breakdown.

## Open

The second order of the spin forces (two exchanges at once, each electron in at most one) can be written with matrix products at the cost of N^3. We did not try it.
