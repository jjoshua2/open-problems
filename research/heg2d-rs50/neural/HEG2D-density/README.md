# Testing the density dependence of the Coulomb correction

> [!WARNING]
> The 21- and 37-electron starting checkpoints exhibit extreme compression modes. Treat the estimates below as conditional on the sampled region. The density scaling remains a hypothesis. [Evidence, equations and replay](../HEG2D-hierarchy).

**Keep the motion-squared term and scale its coefficient with density.** We can replace the six fitted pair coefficients of the outer layer by a softened Coulomb energy on these small, fully polarized examples. On the independent-start 37-electron runs this reduced the energy at rₛ = 40 by 0.46 ± 0.15 µHa per electron and gave an unresolved difference at 75. The underlying determinants, correlation functions, six displacement weights and one reference time remain. No base checkpoint was retrained.

This is a test of two earlier modeling assumptions together. We used only saved configurations from [the 21- and 37-electron transfer runs](../HEG2D-transfer). The evidence concerns three size-density combinations, two densities and one spin sector. No new sampling or official scoring was performed.

## Why the number of electrons cancels

Use atomic units, fractional coordinates $x=R/L$, and the [spacing-scaled displacement](../HEG2D-transfer) $D$. The earlier transfer rule assumes a coefficient on $\sum_i |D_i|^2$ of

$$
\kappa(N,r_s)=5382.305237705831\,\frac{N}{26}\sqrt{r_s/50}.
$$

In the [single-displacement approximation](../HEG2D-laws) to the imaginary-time kernel, matching that coefficient gives $\kappa=L^2/(2\tau)$. For this square cell $L^2=\pi N r_s^2$, hence

$$
\tau(r_s)=\frac{26\pi 50^2}{2(5382.305237705831)}(r_s/50)^{3/2}
=18.9698943\,(r_s/50)^{3/2}.
$$

The power 3/2 follows algebraically from the assumed square-root amplitude scaling. It is **not an independently measured exponent**. The test is whether using this same time to set the Coulomb coefficient works on the other systems. A fixed time has no explicit N either. Finite-size effects in the field, baseline and periodic potential remain possible.

Define the two log-amplitude terms and the trial state by

$$
P=-\tau V_{\ell}(Lx),\quad Q=-\frac{L^2}{2\tau}\sum_i|D_i(x)|^2,\qquad
\Psi(LT(x))=\Psi_0(Lx)\exp(P+Q).
$$

Here $T$ integrates one unit of the displacement in eight subdivisions. The entire baseline sees the preimage. $V_{\ell}$ is the total periodic Coulomb interaction up to an additive constant. We replace only the nearest-image singularity by $\mathrm{erf}(r/\ell)/r$, with $\ell=4\sqrt{\tau}$. The Hamiltonian still uses the bare interaction. The regulator is a modeling choice. [Holzmann et al.](https://arxiv.org/abs/cond-mat/0304165) studied connections between backflow and three-body terms. The present comparison combines our earlier fitted displacement and single-displacement cost, with no claim that this is exact propagation.

## Paired comparisons on saved draws

All energies below are differences in µHa per electron with one estimated standard error. Negative favors the scaled Coulomb equation. The fitted reference is the earlier frozen Gaussian pair term **with the identical displacement, map and Q**. The fixed-time control sets both explicit occurrences of τ to 18.9698943 while keeping the core width at its density-scaled value, isolating the two coefficients. In the first three rows the chains started from checkpoint coordinates. The last two previously started from random positions. NJ includes a neural Jastrow.

| N | rₛ | Baseline and starts | Scaled − baseline | Scaled − fitted | Scaled − fixed time |
|---:|---:|---|---:|---:|---:|
| 21 | 75 | SJB, checkpoint | −1.37 ± 0.57 | −0.24 ± 0.07 | −5.31 ± 0.19 |
| 37 | 40 | SJB, checkpoint | −5.23 ± 1.72 | −0.72 ± 0.16 | −0.58 ± 0.18 |
| 37 | 75 | SJB, checkpoint | −2.06 ± 0.61 | −0.17 ± 0.08 | −5.33 ± 0.25 |
| 37 | 40 | SJB, random | −4.71 ± 1.66 | −0.46 ± 0.15 | −0.31 ± 0.16 |
| 37 | 75 | NJ, random | −1.89 ± 0.68 | −0.02 ± 0.08 | −6.33 ± 0.38 |

A least-squares projection of the old pair amplitude onto the negative softened potential gives effective times 13.44 and 13.61 at rₛ = 40, close to the predicted 13.57. At 75 the fitted projections are 30.92–31.91, below the predicted 34.85. This diagnostic compares functions that already share the same imposed density scaling. It cannot identify the energy optimum.

## Which coefficient matters?

A separate subset uses different draws from the **same chains**. Here we report each control minus the scaled equation, so a positive number is the cost of changing the term. The width, baseline and displacement stay fixed. Fixing the square means replacing τ only in the denominator of Q, keeping the actual cell length L.

| N, rₛ and starts | Fix time in P only | Fix time in Q only | Remove Q | Remove P |
|---|---:|---:|---:|---:|
| 21, 75 checkpoint | +0.45 ± 0.10 | +6.60 ± 0.45 | +9.84 ± 0.47 | +1.98 ± 0.21 |
| 37, 40 checkpoint | +0.85 ± 0.17 | +1.30 ± 0.24 | +22.84 ± 0.91 | +4.71 ± 0.48 |
| 37, 75 checkpoint | +0.26 ± 0.12 | +7.30 ± 0.51 | +9.46 ± 0.52 | +1.58 ± 0.27 |
| 37, 40 random | +0.63 ± 0.25 | +1.45 ± 0.32 | +23.43 ± 1.17 | +5.04 ± 0.62 |
| 37, 75 random, NJ | +0.08 ± 0.12 | +8.10 ± 0.58 | +7.79 ± 0.59 | +1.16 ± 0.27 |

The terms partially compensate. Their individual costs do not add. At 75 an exponent of 1.75 gave lower point estimates than 1.5. At 40 it raised them. Changing the power in these tests holds the width fixed. A third density at fixed size, spin, baseline family and optimization budget would be a better test of the exponent. The most useful next experiment is a small matched-density series with one density withheld, before trying a larger cell.

## Cheap tests of new coefficient rules

For any two scalar multipliers a and b on P and Q, [profile_time.py](profile_time.py) reconstructs the log weight and integrated energy integrand from nine stored numbers per draw. With the geometry held fixed these expressions are exact for the sampled estimator.

$$
\log w=\log\det J+2aP+2bQ,\qquad
e=e_0+ma+nb+ua^2+vab+cb^2.
$$

Use a separate normalization for each candidate. The kinetic expression and change of variables are derived in [the transfer study](../HEG2D-transfer). Arbitrary new fields or core widths require new features.

For a common time adjustment set $a=\exp(h)$ and $b=\exp(-h)$. With $l=\log w$, expectations under the normalized candidate weights, and primes denoting derivatives in h,

$$
E'=\langle e'\rangle+\mathrm{Cov}(e,l'),\qquad
E''=\langle e''\rangle+2\mathrm{Cov}(e',l')+\mathrm{Cov}(e,l''+(l'-\langle l'\rangle)^2).
$$

[response.py](response.py) checks both derivatives against finite differences. A single Newton step from zero on the equally weighted 21/75 and 37/40 checkpoint runs gives a time multiplier **1.08032**. Applying it to the random-start runs gave −0.040 ± 0.052 at 40 and −0.133 ± 0.035 at 75. These are exploratory comparisons. We inspected the multiplier scan before choosing this procedure. The uncertainties condition on the selected multiplier. The gain is small and the original time remains the simpler reference.

## Checks and reproduction

The first calculation takes indices 0, 4, … from 320 stored draws on each of 32 chains, yielding 2,560 configurations per case. The response calculation takes indices 2, 10, …, yielding 1,280 per case. Reweighting overlap for the scaled state on the first set ranged from 46% to 66% of draws before autocorrelation. Errors take the largest of block, whole-chain and delete-one-chain estimates on the paired difference. Prior sampling limitations, reuse of chains, model selection and ratio bias can affect these numbers. The two subsets are disjoint and statistically dependent.

The builder checks the bare periodic potential, directional gradients of all three potentials and the old fitted-state energies and log weights against archived values. The polynomial is checked against direct evaluation with and without Q. The two stages together used about 44 CPU seconds from existing draws.

For normal use only NumPy and Python are needed. Run from this directory.

```bash
sha256sum -c --quiet SHA256SUMS
python replay.py
python profile_time.py
python response.py
```

The files in series/ store the baseline energy, old pair amplitude, softened potential, six log weights and six energy integrands in the order in replay.py. The files in profile/ store the polynomial coefficients above. Each includes the seed and baseline checkpoint hash. The archived reports are [primary](summary.json), [controls](profile.json) and [time response](response.json).

To rebuild from coordinates, use a disposable copy with SciPy, Numba and a C++ compiler. Set data to the earlier transfer data directory. If its local coordinate caches are absent, the first subshell regenerates only the five small ensembles. Rebuilding trajectories can change roundoff and chain histories across machines. The archived fitted-state check requires matching trajectories. Replaying the supplied summaries needs no sampling.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=2
T=../HEG2D-transfer
(
  cd "$T"
  for s in 21_P_21_0_75 37_P_37_0_40 37_P_37_0_75; do
    test -f "data/$s.npz" || python draw.py "$s"
  done
  for s in 37_P_37_0_40 37_P_37_0_75; do
    test -f "data/fresh$s.npz" || python fresh.py "$s"
  done
)
ln -s "$T/data" data
export PYTHONPATH="$T:${PYTHONPATH:-}"
g++ -O3 -march=native -ffast-math -I"$T" -fPIC -shared kernel.cpp "$T/radial.cpp" -o radial.so
python build.py
python build.py --profile
```
