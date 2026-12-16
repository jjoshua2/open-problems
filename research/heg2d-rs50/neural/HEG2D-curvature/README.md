# Which correlations survive a refit?

> [!WARNING]
> I withdraw the recommendation to use 2P + 6C. The outer curvature term can strongly favor crowded configurations. Several starting checkpoints have a separate compression problem. Treat the comparisons below as conditional on the region sampled. [Evidence, equations and replay](../HEG2D-hierarchy).

**The three-electron part of the squared displacement helped on all five test runs. A four-electron correction helped at 37 electrons at two densities.** At 26, the existing wavefunction already has a compact correction and the extra four-electron term had no clear benefit. At 42, a simple formula improved the energy but the test isolating its four-electron part was inconclusive.

These are exploratory paired estimates using saved configurations, with no new sampling or leaderboard score. We count distinct particle labels in the **added log amplitude**. The Hamiltonian is unchanged, and the starting states and coordinate map are many-body throughout.

![Paired energy savings for each change](curvature.png)

## A candidate with one adjustable number

Start from the [density rule](../HEG2D-density) and [spacing-scaled displacement](../HEG2D-transfer). In atomic units use fractional coordinates x, box length $L=r_s\sqrt{\pi N}$, displacement $D(x)$, its symmetric derivative $H=\nabla_xD$, and $\tau=18.9698943(r_s/50)^{3/2}$. Define

$$
P=-\tau V_{4\sqrt{\tau}}(Lx),\qquad Q=-\frac{L^2}{2\tau}D^TD,\qquad
C=-\frac{L^2}{2\tau}D^THD=\tfrac12 D\cdot\nabla_x Q.
$$

The derivative identity is exact for this field. In particular, $Q(x+hD)=Q(x)+2hC(x)+O(h^2)$. Thus C measures how the squared motion changes along the displacement. It requires no additional radial functions. The coefficients below are empirical.

$$
A_\lambda=(1+\lambda)P+(1-\lambda)Q+6\lambda C,\qquad
\Psi(LT_d(x))=\Psi_0(Lx)\exp[dA_\lambda(x)].
$$

$T_d$ makes eight updates of length $d/8$ using the same D. Only the nearest-image Coulomb singularity in P is softened with an error function. The energy uses the original bare periodic potential. The default d is 1 for 21, 37 and 42, and 1.6 for the older 26-electron [compact bridges](../HEG2D-balance). All within-row comparisons hold the map, baseline and nodes fixed.

At λ = 0 the earlier equation is P + Q. A joint fit using the polarized 21/75 and 37/40 pilot runs gave weights (1.978, −0.070, 5.965) on (P, Q, C). Rounding them gives **2P + 6C**, the λ = 1 endpoint. This rounding and the choice of comparisons followed exploration of the archived data. The test configurations did not enter those fit gradients, but we saw their results while developing the model.

### Can we choose λ cheaply?

[adapt.py](adapt.py) computes the first two derivatives of the normalized energy from the pilot only, by differentiating the quadratic energy integrand and exponential weights as in [the earlier response calculation](../HEG2D-density). For positive curvature, take one Newton step, clipped to the interval [0, 1]. The two 26-electron pilots receive equal weight. No stochastic optimization is needed for this step.

Here and in the remaining tables, **positive means energy saved** in µHa per electron. Errors are one estimated standard error. This table uses the second, disjoint subset of each archived test run. All entries compare with P + Q at the same duration.

| N, rₛ and baseline | Fixed 2P + 6C | Pilot λ | With pilot λ | Unrounded joint fit |
|---|---:|---:|---:|---:|
| 26, 50 compact A | −1.17 ± 0.49 | 0 | 0 by construction | −1.69 ± 0.51 |
| 26, 50 compact B | −1.98 ± 0.63 | 0 | 0 by construction | −2.40 ± 0.67 |
| 37, 40 polarized SJB | +0.84 ± 0.31 | 0.710 | +0.85 ± 0.22 | +0.85 ± 0.30 |
| 37, 75 polarized NJ | +0.82 ± 0.15 | 1 | +0.82 ± 0.15 | +1.14 ± 0.16 |
| 42, 50 balanced NJ | +1.70 ± 0.38 | 1 | +1.70 ± 0.38 | +2.12 ± 0.39 |

At matched duration 1 the fixed endpoint still lost 0.87 ± 0.35 and 1.11 ± 0.34 on the 26-electron states. Duration alone cannot explain the difference. At duration 1.6 the 37-electron estimates still favored the endpoint but weight overlap fell to 17–22%. The two 26-electron checkpoints had opposite signs for the pilot slope. The zero selected by their mean should be retested.

A more flexible fit on the same two polarized pilots, with six radial controls and the pair diagonal added, saved 1.65 ± 0.41, 1.54 ± 0.22 and 3.44 ± 0.59 respectively on the 37/40, 37/75 and 42/50 test rows. It lost 3.05 ± 0.79 and 3.50 ± 0.87 on 26. This is evidence against assuming that the largest observed gain will generalize.

## Separating two, three and four labels

Write $D_i=\sum_{j\ne i}d_{ij}$ with $d_{ji}=-d_{ij}$. Sum periodic images for the **same neighbor** before squaring. The two-label part of $D^TD$ is $2\sum_{i<j}|d_{ij}|^2$. The remainder has three distinct labels. We denote the corresponding split of Q by $Q_2+Q_3$.

With $J_{ij}=\partial d_{ij}/\partial(x_i-x_j)$, the graph Laplacian form of H gives

$$
D^T H D=\sum_{i<j}(D_i-D_j)^TJ_{ij}(D_i-D_j).
$$

For each edge let $u=2d_{ij}$, $w_k=d_{ik}-d_{jk}$ and $W=\sum_{k\ne i,j}w_k$. Then $D_i-D_j=u+W$. Multiply the following edge terms by the prefactor in C and sum to obtain $C_2,C_3,C_4$.

| Labels | Edge contribution |
|---|---|
| Two | $u^TJ_{ij}u$ |
| Three | $2u^TJ_{ij}W+\sum_k w_k^TJ_{ij}w_k$ |
| Four | $W^TJ_{ij}W-\sum_k w_k^TJ_{ij}w_k$ |

[test_partition.py](test_partition.py) checks these identities against explicit enumeration with eight particles. [curvature.cpp](curvature.cpp) computes the low-order parts and their derivatives without enumerating four indices. The full C is obtained directly from the field and its derivative. Its gradient uses $2H^2D+((D\cdot\nabla)H)D$ before the prefactor.

### How much do lower-order terms recover?

The first column compares the pair amplitude (P, Q₂ and six radial functions) with the same basis plus Q₃. The second compares (P, Q₂, Q₃, C₂, C₃ and the six radial functions) with that basis plus C₄. Both arms are independently refitted on the same pilots. The first column uses the first subset, the others the second. The last column just deletes $6C_4$ from the fixed endpoint and leaves its other coefficients alone.

| Test run | Gain from Q₃ after refit | Gain from C₄ after refit | Cost of deleting 6C₄ without refit |
|---|---:|---:|---:|
| 26 A | +6.55 ± 0.98 | +0.01 ± 0.11 | +1.69 ± 0.59 |
| 26 B | +5.70 ± 1.48 | −0.01 ± 0.11 | +2.18 ± 0.58 |
| 37 at 40 | +2.20 ± 0.38 | +1.85 ± 0.37 | +2.69 ± 0.33 |
| 37 at 75 | +0.60 ± 0.17 | +1.57 ± 0.27 | +1.21 ± 0.18 |
| 42 at 50 | +2.03 ± 0.52 | +0.51 ± 2.01 | +3.00 ± 0.44 |

The 26 results illustrate why simple deletion can mislead. Lower-order coefficients can compensate. The 37 result survives changing the kinetic penalty from 0.01 to 0.003 or 0.03. Adding C₄ to the unmodified reference alone with multiplier 3 saves only 0.39 ± 0.16 and 0.27 ± 0.09 at 37. The larger gains depend on adjusting lower orders together. These findings concern the particular finite bases above. A different lower-order basis might close the gap.

### Spin

For spin signs $s_i=\pm1$ we tested $S_i=\sum_j s_i s_j d_{ij}$. The new features are the signed pair diagonal, the three-label part of $S^TS$ and the three-label part of $D^TS$, with the same scale and sign as Q. They collapse to existing terms at full polarization. At balanced spin, fitting the extra features with the radial and Q basis yielded savings of −0.23 ± 0.54 and +0.61 ± 0.57 on the two 26 cases and −1.15 ± 1.60 on 42. There is no clear benefit here. The starting wavefunctions already include spin dependence. We did not compare two polarizations at matched N and density.

### Prior work and next experiment

[Kwon, Ceperley and Martin (1993)](https://doi.org/10.1103/PhysRevB.48.12037) studied three-body correlations and backflow in the two-dimensional gas. [Holzmann, Bernu and Ceperley (2006), Eq. 6](https://doi.org/10.1103/PhysRevB.74.104510) used a vector–tensor–vector four-body amplitude in liquid helium-3. The experiment here ties the full derivative tensor to one existing displacement, splits it by particle labels and tests its transfer. No claim of priority for four-body amplitudes is made.

### Does the inner correction explain the 26-electron result?

We found the archived intermediate states and ran the same unit-duration outer comparison both before and after the existing inner compact correction. [inner.py](inner.py) uses the same saved mixture draws, reweighted to each state. The energy **cost** of switching to 2P + 6C was 0.04 ± 0.42 and 0.19 ± 0.42 µHa/e before the inner correction. After it, the costs rose to 0.87 ± 0.35 and 1.11 ± 0.34. The paired increases were **0.83 ± 0.30 and 0.91 ± 0.37**. The slope of energy at λ = 0 changed sign in both checkpoints. The relative weight ESS exceeded 78% in all four comparisons before accounting for autocorrelation.

This suggests the strength of a new layer should depend on the corrections already present. Removing the inner layer did not establish an outright win at 26. This is a retrospective test on the same starts. The next independent check should freeze the one-step rule before sampling and compare matched baseline families at two densities in the same small cell.

## Reproduction

From this directory with Python 3.11+, NumPy and SciPy, replay the archived results. The plot also uses Matplotlib. No simulations are required.

```bash
sha256sum -c --quiet SHA256SUMS
source env.sh
python report.py
python inner.py
python plot.py
```

[results.json](results.json) includes the fitted vectors, sensitivity checks and the pilot derivatives. Unlike the savings tables, stored comparisons are **candidate minus control**, except pair_cost and signed_pair_cost which are the restricted minus expanded model. Each comparison stores the difference, paired standard error, relative weight ESS of the first state, largest individual normalized weight and largest chain mass. The order of columns for the first subset is P, Q, Q₂, signed Q₂, spin square, mixed square, C and six radial basis functions. In the second and alternate-duration subsets the signed Q₂ and spin square slots are reused for C₂ and C₃. Each row stores the log Jacobian including prior sampler correction, the energy with zero new amplitude, 13 amplitude features, 13 linear terms and the upper triangle of the 13 × 13 kinetic matrix. The coefficients include the duration.

The fit uses exact normalized reweighting of the stored sample objective with a quadratic penalty on the change from the starting amplitude measured by the mean kinetic matrix. Its nearly null directions are removed after diagonal scaling. The restricted pair fit starts from P + Q₂, the other main comparisons from P + Q. Errors are the largest of chain jackknife and paired influence estimates with blocks of 5, 10, 20 and 40 draws. They exclude fit selection, prior mixing errors and possible reweighting bias.

For 26, pilots 648113/114 are compact and five-step mixtures and tests 648221/222 are separate compact and eight-step mixtures from [HEG2D-balance](../HEG2D-balance). Each subset uses 24 chains × 40 draws starting at index 0 or 5 with stride 10. For [HEG2D-transfer](../HEG2D-transfer), pilots use SJB checkpoint starts and tests use the random-start archives called fresh, with the neural Jastrow (NJ) at 37/75 and 42/50. Each subset uses 32 chains × 40 draws starting at index 2 or 6 with stride 8. Different subsets share chains. They do not represent independent replications. No test used a new sample generated for this study.

### Independent implementation checks

[state_curvature.py](state_curvature.py) implements the unit-duration SJB and neural Jastrow trials in JAX using the sibling HEG2D-transfer adapters and parameters. Its build and build_neural functions default to the rounded endpoint. For other λ use wrap(instance, base, mixing). It does not wrap the older 26-electron stack. [check_state.py](check_state.py) checks exchange signs, translations, values and gradients against the forward calculation on four archived configurations per test state, with one full gradient per case. The [recorded errors](verification.json) test implementation agreement only. No independent energy verifier measurement is claimed.

```bash
source env.sh
bash compile.sh
python test_partition.py
python check_state.py
```

Building the coefficient archives again requires local coordinate caches. Source env.sh with T and C pointing to the transfer and density study directories. Set B to the directory containing the state, phys and arms archives from the balance study. The sibling READMEs describe cache regeneration. In a disposable copy run the commands below. The first and second extractions compare log weights and energies against archived references and check all added feature gradients by finite differences. The alternate-duration control has no prior reference. All three reuse the same starts.

```bash
python extract.py series
python extract.py detail
python extract.py duration
python inner.py --generate --write
python report.py --write
```
