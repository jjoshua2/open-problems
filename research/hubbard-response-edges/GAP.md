# A better warning that two Krylov steps will miss the ground state

**Research only.** On 108 additional small Hubbard cases the new formula predicted the energy error to within a factor of two **96 times**. The previous gap-aware formula did so 68 times. The largest miss pointed to a [different symmetry sector](FERRO.md), even though the free filling was unique.

[Plan and frozen code](https://github.com/jjoshua2/open-problems/tree/d59fc86d0dc9015490f2517a8d6b52cc51082f96/research/hubbard-response-edges) · [Predictions](new_forecasts.csv) · [Numerical solutions](new_solutions.csv) · [Metrics](new_metrics.csv) · [Audit](gap-audit.log)

## What to compute

Use hopping units t = 1. L is the number of sites. Start with a product of identical up and down Slater determinants occupying the free lowest orbitals. Multiply by exp(−gD), where D is double occupancy, and optimize g in that single parent. Call its total energy $E_p$. Keep the same g in the next comparison.

When free orbitals tie across the filling boundary, freeze the lower orbitals and take **all** choices in the tied shell, independently for each spin. Diagonalize H in the span of the resulting weighted products with their overlap matrix to get $E_s$. Do this before applying H to grow any Krylov space. Set $E_s=E_p$ for a unique filling. The predictor needs no interacting ground-state eigenvectors.

Now take the original single parent through two Krylov steps. Write $E_2$ and $v=\mathrm{Var}_{2}(H)/L$ for the total variational energy and variance per site of the lowest vector in the span of the parent, H times the parent and H² times the parent. Define $d=\max(0,E_p-E_s)/L$. For positive v, the fitted forecast of $(E_2-E_{\rm exact})/L$ is

$$
\widehat{\epsilon}=\exp(-1.14084554)\,v^{1.09875113}(1+d/v)^{1.70531822}.
$$

The fit uses ordinary least squares on log error on 81 ladder observations. There is one extra physical measurement beyond variance. The initial shell splitting measures how costly the arbitrary occupied combination is. The variance of the current vector can be small while a lower sector is completely missing. The difference inside the shell exposes some of these failures.

## What changed on independent tests

[Earlier small-cell work](../hubbard-shell-sectors/README.md) used 27 ladder specifications for training with U = 4, 8, 12. We revisited the old 84-test set while developing the feature. There, the within-factor-two count went from 43 for variance alone and 66 for the old clipped-gap model to 79 for this formula. Those comparisons are exploratory. [All variants](gap_models.csv) · [case-level estimates](gap_cases.csv).

Before generating any new reference labels we [fixed the designs and metrics](GAP_DESIGN.md). The 36 new specifications vary geometry, periodic, antiperiodic and open boundaries, diagonal hopping and particle count. Each was tested at U = 3, 7, 13. The solver [wrote all predictions](gap_holdout.py) before solving. All forecasts matched the resulting table and the maximum ground-state eigenpair residual was below 1.4 × 10⁻¹¹. Dimensions ranged from 1,296 to 48,400. These references are numerical eigensolutions.

| Predictor | Within 2× of actual error | Median multiplicative miss | Mean absolute error per site |
|---|---:|---:|---:|
| Variance | 42/108 | 2.435 | .03769 |
| Variance and tie flag | 63/108 | 1.808 | .03142 |
| Previous variance, tie flag and gap | 68/108 | 1.696 | .02934 |
| **Initial shell energy and variance** | **96/108** | **1.205** | .01310 |
| Use the old gap formula on closed shells | 96/108 | 1.214 | **.01291** |

* With ties, the new formula improved 36/66 to **64/66**. Without ties both formulas reached 32/42. On that latter subset mean absolute error rose from .00212 to .00259. The hybrid keeps the improvement on tied shells and uses the old formula elsewhere.
* Against the previous gap formula, the new predictor reduced overall mean absolute error by 55%. A paired bootstrap resampling all three couplings of a graph together gave a 95% percentile interval of [.00947, .02382] per site for the reduction. The within-factor-two rate increased by 25.9 percentage points, interval [12.0, 39.8]. The cases share lattice families. These intervals describe this design and do not establish transfer to arbitrary Hamiltonians.
* The worst new miss was 4×3 PP, three electrons of each spin, diagonal hopping −.3 and U = 13. Predicted .00986 per site, observed .05034. The free gap is .4 so d vanishes. The [follow-up](FERRO.md) identifies why adding more iterations to this starting vector cannot close the gap.

This is a diagnostic for a particular solver. It is neither an energy bound nor a correction to apply to a reported variational energy. The 6×16 and 6×32 response determinants mix spins and do not have this single free-product structure. We did not use the fitted formula to adjust either large-cell estimate. The opportunity there is to build competing sectors and measure the actual energy splitting.

## Checking the forecast against a competitor

The [spin competitors](SPIN_SCAN.md) provide a [lower bound on the original error](ERROR_FLOOR.md). In a retrospective check the worst underestimate fell from 5.11× to 1.76× across 192 evaluation cases. The new test raises the 108-case count from 96 to 100. Only the first 96 were counted under the frozen forecast. The [full spin sequence](CROSSINGS.md) is now established on the worst miss.

## Reproduce

Use the sibling [small-cell code and data](../hubbard-shell-sectors/) in the same checkout, with NumPy and SciPy. Run in this directory in a clean copy.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 gap.py
python3 gap_holdout.py
python3 gap_audit.py
~~~

The first script explores the 165 old observations. The second fits only the ladder labels and writes the new predictions, then computes all references. The third checks alignment and reference residuals and resamples 36 graphs with replacement 20,000 times. The exact model parameters and aggregate tables are archived with the scripts.
