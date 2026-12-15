# Collective modes on the 26-electron square cell

All quantum differences below use candidate minus reference in microhartree per electron. Negative is favorable. These are research calculations on two distinct frozen [box checkpoints](../grouped-results). Neither their mean nor a paired difference is a new leaderboard score.

## Classical Coulomb calculation

[Enumerating](../square26_modes.py) triangular integer matrices of determinant 26 gives 42 compatible Bravais subgroups before identifying square symmetries. Every one has a negative curvature direction. The best Bravais energy has a representative with reciprocal vectors A = (3, −4), B = (2, 6) and C = A+B. Its lowest displacement pair has wave vector (2, 1) and polarization approximately (−0.4805, 0.8770). Unconstrained relaxation seeded along this mode lowers the classical potential by 11.14624 µHa/e. Four harmonics recover 99.38% of that particular drop. This tests one basin of a classical potential. It gives no bound on the quantum energy gain. [Coordinates and eigenvalues](classical.json)

## Quantum amplitude experiment

We multiply each state by exp(F d). Features use normalized particle densities ρ(k) = Σ exp(2πi k·x)/√26 for fractional x. [The feature code](../modes.py) takes the real part and averages over the symmetries of the square. Each product has zero net wave vector. This preserves particle exchange and translation symmetries and leaves the nodes fixed.

The power control uses four orbits with representatives A, (5, 0), C, B. The full model adds three products with vectors (A+iq, B−iq, −C) for i = 0, ±1 and six with (G+iq, G−iq, −G, −G) for G = A, B, C and i = 1, 2. Both arms use one damped quadratic fit per checkpoint. See [fit_modes.py](../fit_modes.py).

| Change | Local energy | Integration by parts |
|---|---:|---:|
| Four powers vs frozen | +0.0024 ± 0.0184 | −0.0106 ± 0.0119 |
| All thirteen vs frozen | +0.0242 ± 0.0414 | −0.0211 ± 0.0165 |
| Extra nine vs four powers | +0.0218 ± 0.0332 | −0.0106 ± 0.0116 |

No resolved benefit. The full local and integration-by-parts estimates differ by 0.0453 ± 0.0365 on the same samples. Minimum normalized weight overlap is 0.9987. [JAX parity checks](https://github.com/jjoshua2/open-problems/actions/runs/49453645976) on 16 evaluations gave maximum energy error below 2.8e−14 Ha/e. This tests the implementation, not sampling convergence.

## Exploratory coordinate derivatives

For an infinitesimal coordinate displacement u the score is O = u·∇ log|ψ|. [shear.py](../shear.py) reports 2 cov(E, O)/sd(O), the energy slope per unit standard deviation of the log-amplitude perturbation. It uses all eight original seeds, with 96 independent chains per checkpoint and a delete-one-chain jackknife. These are screening measurements. A slope is not a finite energy reduction. Near-node tails can make the jackknife optimistic.

| Direction | 310052 | 685120 |
|---|---:|---:|
| Longitudinal pair | −15.24 ± 1.06 | −7.65 ± 1.15 |
| Transverse pair | +0.15 ± 1.19 | +1.24 ± 1.10 |
| Longitudinal sidebands | −0.68 ± 0.95 | −0.74 ± 1.04 |
| Transverse sidebands | +0.56 ± 1.11 | +0.85 ± 1.19 |

The longitudinal pair direction is the clearest follow-up. The sign repeats in each half of both datasets. A matched finite coordinate test is needed before drawing conclusions about changes to nodes. [Detailed diagnostics](shear.json)
