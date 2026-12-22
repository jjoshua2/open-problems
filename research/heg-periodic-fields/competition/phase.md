# Which trial wins around melting?

Energies in µHa per electron. The fluid and crystal in each comparison have the **same** Hamiltonian, geometry, twist and number of electrons. Positive gaps favor the crystal. Errors describe Monte Carlo sampling. State selection, imperfect optimization, finite size, the choice of twists and possible sampling bias are additional uncertainties.

## The center of mass changes the winner

At 64 electrons and $r_s=32$ the polarized fluid beat the pinned polarized crystal by $2.90\pm1.10$. Removing the pinning recovered $8.88\pm0.18$, leaving the projected crystal lower by $5.98\pm1.13$. Both 128 twists also favored the projected crystal.

| $r_s$ | 64 at 10 | 128 at 10 | 128 at 11 | 128 equal mean |
|---:|---:|---:|---:|---:|
| 30 | 0.58 ± 1.59 | 0.22 ± 2.31 | 9.00 ± 2.43 | 4.61 ± 1.68 |
| 31 | 3.46 ± 1.32 | 3.85 ± 2.11 | 10.81 ± 2.19 | 7.33 ± 1.52 |
| **32** | **5.98 ± 1.13** | **6.93 ± 1.95** | **12.61 ± 2.01** | **9.77 ± 1.40** |
| 33 | 8.21 ± 1.00 | 9.58 ± 1.81 | 14.36 ± 1.89 | 11.97 ± 1.31 |

Here the gap is fully polarized fluid minus projected fully polarized crystal. A 1 in a twist label denotes half a reciprocal period. [All energies and contrasts](data/race.json) come from [these differences](compare_cells.py). The mean is descriptive. Two twists do not determine a twist integral. At 30 especially, the apparent 128 advantage depends strongly on the twist.

Only 32 was directly sampled. [Transport](transport.py) keeps each sector's nodes fixed and changes the cusp in proportion to $r_s$ and the first 18 smooth coefficients in proportion to $\sqrt{r_s}$. Higher corrections and localization widths stay fixed. For log change $u$, weights $e^{2u}$ and $K_r=5\cdot10^5/(Nr^2)$ the common local estimator is

$$
(32/r)^2 T_{32}+(32/r)V_{32}+K_r |\nabla u|^2.
$$

This follows by integration by parts. For translated matrix elements replace $T_{32}$ by the mean of the two endpoint kinetic energies. Both endpoints share the envelope. The four rows are highly correlated. The optional two-scale response fits in the trend files reuse data and are excluded from the table.

### Spin and orbital controls

| 64 at 32 | $N_\uparrow$ | Energy | $S_c(G_\triangle)/N$ on the direct bank |
|---|---:|---:|---:|
| [Balanced](data/PM32.json) | 32 | −30048.42 ± 1.75 | .02147 |
| [Different last pair per spin](data/split32.json) | 32 | −30048.27 ± 2.40 | .02129 |
| [Elliptic occupation](data/nematic32.json) | 32 | −30034.54 ± 1.77 | .02187 |
| [Quarter polarization](data/quarter32.json) | 40 | −30042.46 ± 1.40 | .02145 |
| [Half polarization](data/half32.json) | 48 | −30043.32 ± 1.61 | .02120 |
| [Polarized](data/FM32.json) | 64 | −30062.70 ± .74 | .02379 |
| [Projected stripe crystal](data/movestripe32.json) | 32 | −30062.62 ± .72 | .09335 |
| [Projected polarized crystal](data/moveWCfm32.json) | 64 | −30068.68 ± .85 | .09842 |

The [three-vector average](data/structure.json) uses **pinned** crystal samples. The 128 values are .01014–.01032 for the balanced fluid, .01138–.01196 for the polarized fluid and .08542–.08734 for the polarized crystal. The fluid's normalized peak roughly halves. Crystalline order was built into one family. In the fully polarized state the finite-wavevector spin and charge factors coincide identically.

The balanced fluid lies $14.28\pm1.91$ above the polarized fluid at 64 and $11.63\pm1.80$ above it in the 128 mean. **These are variational differences between specific families.** For spin-independent interactions and a common twist, applying the total spin lowering operator repeatedly to a saturated eigenstate gives an equal-energy state in the balanced sector. The unrestricted minimum there cannot exceed the fully polarized minimum. Two balanced Slater blocks with different exchange nodes need not contain this multiplet. A direct way to improve the test is to include its balanced component as a control and optimize states of definite total spin. The earlier finding of a paramagnetic fluid and antiferromagnetic crystal by [Drummond and Needs](https://arxiv.org/abs/1002.2101) makes trial imbalance particularly important to resolve.

### Implementation and checks

* [64 training](compete.py) uses an $8\times8$ triangular supercell, with two independent short joint updates of charge and available spin pair coefficients, all six mixed terms, three backflow coefficients and the localization width for crystals. The two groups of orbitals in the split control have exactly the same total free kinetic energy as the original. The elliptic control uses one fixed deformation. No continuous nematic scan was made. The parent's higher layers and polynomial backflow are inherited, with the indicated spin terms cleared for polarized starts. The new fields use Euclidean displacements tapered by $(1-(r/6)^8)_+^3$.
* Each update uses every other save from 10 chains of 192. Final evaluations use 16 fresh chains of 560 after 2,800 burn-in steps with stride 6. [128 transfer](largecell.py) uses $U=((12,-8),(-2,12))$, doubles the three centering constants and spin count and keeps the 64 fit. Both spins have the same boundary twist, with closed free shells for the two fluid choices. Each state uses 12 chains of 352 after 2,200 burn-in steps at stride 6. The localized orbital cutoff is 9.4 inside half the smaller cell height. The triangular Madelung check agrees at three Ewald splittings. Checks include derivative traces, boundary signs and matching the parent at zero correction.
* The first 64 pilot fits used an incorrect feature stride. A first 128 run used the wrong size in its opposite-spin swap condition. Both were discarded. Corrected code tests the feature stride at the start, interior and end of each training batch and requires $0<N_\uparrow<N$ for swaps. The final data still include start differences of −2.43 and +2.44 standard errors on 128 PM 10 and FM 11. The latter also has a kinetic balance of $18.71\pm7.85$. The ordinary gradient-squared estimator can have very heavy tails.
* [Translation integral](momentum.py) checks signed invariance under the two common lattice translations. Uniform and wrapped Gaussian displacements use a 4/92/4 endpoint/midpoint mixture as in [the earlier projection](../lattice/translate.py). Use two shifts per saved configuration and resample entire chains together. At 32, the Gaussian estimate $10^6 d a/(4Nr_s^2)$ for precision $a$ predicts 8.69 and 4.35. The measured 128 savings are [4.40 ± .14](data/moveLWCfm0.json) and [4.28 ± .17](data/moveLWCfm1.json). Signed weight fractions at 32 exceed .92 for the polarized crystals. They measure weight overlap only.

## What causes the curvature at low wavevector?

[Reanalysis](curvature.py) of the previous 128 balanced fixed-node banks uses the actual numbers 17, 47 and 82 of half-grid modes in the three unit bands. The weighted mean below 3 increases by $.000404\pm.000096$, repeated at $.000493\pm.000135$ on independent spin-swap chains. Most weight redistributes between bands. Exact conservation below 3 is unsupported.

Let $u=(\sqrt{r_s}-\sqrt{30})/(\sqrt{33}-\sqrt{30})$ and $D=\log(|\psi_{33}|^2/|\psi_{30}|^2)$. Test an exponential interpolation $p_u\propto p_0 e^{uD}$ using **only the endpoint functions** as the two shapes. Differentiate its normalized average twice to find

$$
\frac{d^2\langle A\rangle_u}{du^2}
=\left\langle (A-\langle A\rangle_u)(D-\langle D\rangle_u)^2\right\rangle_u.
$$

Thus a linear change in log density produces curvature of a measured structure factor even in a single smooth family. For the middle excess $(S_{31}+S_{32}-S_{30}-S_{33})/2$ split the result into the line between endpoints in $u$, the additional change under this exponential interpolation, and the difference of actual trial functions from the interpolation. Units below are $10^{-6}$.

| Spin band | Line | Nonlinear response | Remaining path difference | Measured total |
|---|---:|---:|---:|---:|
| Below 1 | 75.33 | 5.23 ± 20.44 | 2.68 ± .13 | 83.25 ± 19.19 |
| 1–2 | 61.40 | 93.21 ± 20.12 | 2.05 ± .14 | 156.65 ± 20.81 |
| 2–3 | −47.00 | 14.94 ± 15.14 | −3.76 ± .13 | −35.82 ± 15.53 |
| All below 3 | 2.14 | 39.00 ± 4.46 | −1.14 ± .04 | 40.00 ± 4.53 |

In the 1–2 band the midpoint cumulant approximation gives 93.06. On independent swap chains the nonlinear term there is $49.06\pm30.50$ and the path difference $2.55\pm.18$. The signal is clearer for the combined low band, with nonlinear term $28.93\pm7.20$ and path difference $-1.13\pm.05$. The tiny remaining differences are measurable because estimators share configurations. They describe how the chosen amplitudes interpolate. The calculation uses the original four banks to integrate the endpoint prediction, then uses separate 32 swap samples for the repeat. See [implementation](tilt.py), [pooled](data/tiltbase.json) and [swap](data/tiltswap.json).

These results supply a smooth explanation for the broad-band curvature. Equal-time spin fluctuations alone do not establish a Stoner instability. The energy tests leave room for states outside the selected families, especially a translation-restored balanced crystal at 128, more flexible balanced nodes and states with spatially varying spin or charge order. No intermediate phase or thermodynamic transition density is established.
