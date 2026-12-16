# What a triangular electron gas taught us about the square

[Earlier 26-electron geometry study](CELL.md) · [First predictions](star/first.md) · [Density test](star/second.md) · [Fresh Gaussian and kinetic tests](star/third.md) · [Summary](star/summary.json) · [Replay](replay_star.sh)

A single charge coefficient from 13 polarized electrons on a triangular torus improved four fresh polarized trials, including two square cells. The same correction increased energy on the balanced neural 26-electron trials. The strongest general result concerns the **change in the motion and amplitude costs**. Each shifts by roughly the same amount in opposite directions. The mixed saving changes much less.

All energies are µHa per electron. Positive savings lower variational energy. Errors are one estimated sampling SE. The experiments use continuous coordinates in square or triangular periodic cells, with no imposed particle lattice. Comparisons are within a fixed Hamiltonian. The conclusions concern this family of states and maps. They establish neither ground-state accuracy nor a leaderboard improvement.

## A one-number transfer test

[Registration 5de320b](https://github.com/jjoshua2/open-problems/commit/5de320b473777cb68f293d534d556be96fffc368) · [Source derivatives](star/training.json) · [Implementation](star_gauss.py)

At motion and amplitude settings 8/8 add this to the input log wavefunction, with one representative per reciprocal pair, $q=r_s|k|$ and $q^2<4\pi(14.5)/26$.

$$
\Delta U=-\frac{a}{N}\sum_{k\in K_+}e^{-q^2/4}(|\rho_k|^2-N),\qquad
a=0.3195446656\,(r_s/30)^{3/2}.
$$

The coefficient comes entirely from the triangle at 13/30. Write $g_q=-e^{-q^2/4}$ and let $d$ be the energy gradient over charge shells at the reference point. Let H be the weighted kinetic quadratic coefficient of the transported gradients. Minimizing $a g^T d+a^2g^T H g$ gives $a_{30}=-g^Td/(2g^THg)$. This is a metric approximation. The exact finite change includes reweighting. We chose the profile and time dependence after seeing the first two batches, including square data. Only the following four cases test the frozen rule. The source wavefunction and transport already contain fitted parameters.

| New test | Saving vs 8/8 | ESS fraction | Predicted ΔM | Measured ΔM | Measured ΔA | Measured ΔI |
|---|---:|---:|---:|---:|---:|---:|
| [Square 13/22](star/s22_gauss.json) | 7.37 ± 1.35 | .690 | 23.29 | 23.90 ± .38 | −22.10 ± .45 | −.59 ± .17 |
| [Triangle 13/22](star/t22_gauss.json) | 8.10 ± 1.37 | .678 | 21.96 | 23.14 ± .39 | −19.87 ± .46 | −.97 ± .16 |
| [Square 13/42](star/s42_gauss.json) | 6.20 ± 1.48 | .581 | 17.85 | 18.97 ± .33 | −16.25 ± .41 | −.83 ± .13 |
| [Triangle 19/22](star/t19_gauss.json) | 3.03 ± 1.37 | .582 | 25.11 | 25.78 ± .52 | −23.92 ± .53 | −.65 ± .19 |

The [shell equation](SHELL.md) predicts $\Delta A=-\Delta M$ and $\Delta I=0$ to leading order. All four passed the registered sign and small-interaction tests. The small negative ΔI is consistent in sign and resolved in several cases. The joint change ΔG is positive, 1.21 to 2.30. The cancellation is approximate. The Gaussian changes only smooth finite modes, leaving the short-distance slope unchanged. At 19/22, constant strength gave −2.07 ± 2.15. At 13/42, square-root scaling gave 6.41 ± 1.07. These data do not uniquely select the 3/2 exponent.

### Where it fails

In a separate [exploratory return test](star_return.py) we applied the same Gaussian to saved balanced neural trials. At 42 the older 16-step square state lost 8.76 ± 1.42 and its triangular counterpart lost 6.02 ± 1.92. The corrected 24-step states lost 5.30 ± .90 and 4.50 ± 1.01. Short-guide triangular 8/8 losses were 6.37 ± 1.28 at 30 and 9.15 ± 1.10 at 42. The long-guide 8/8 tests at 42 failed admission. Quarter and reversed-quarter controls, 36 and 50, and all flags are in [square 42](star/metric_return.json), [triangle 42](star/tri42_return.json), [short 30](star/trishort30_return.json), [short 42](star/trishort42_return.json), [square 36](star/dense_return.json) and [square 50](star/hold_return.json). Spin, checkpoint, particle count and charge treatment change together. Use a new derivative measurement before applying this correction to a different family.

An earlier [charge replacement](star_charge.py) multiplied the ideal finite-shell RPA coefficient by $1-Kq^2/(D+q^2)$ on retained shells. With $K=1/2,D=4$, initial square and triangle 13/30 savings were 4.45 ± 1.28 and 4.17 ± 1.29. All three admitted [second-batch](star/second.md) predictions failed. The costs were 33.74 ± 3.02 and 26.83 ± 3.10 at 13/14 and 7.44 ± 1.78 at square 9/30. The larger asymptotic suppression with $K=2/3$ also failed. The chosen finite-band shape cannot be deduced from the cusp alone.

## Four-corner pricing and the effective exponent

For motion depth and amplitude index in 4,8 define $M=E_{44}-E_{84}$, $A=E_{44}-E_{48}$, $I=E_{84}+E_{48}-E_{44}-E_{88}$ and $G=M+A+I$. These are signed savings. The [power and oscillator](star_law.py) were fixed before each draw. We used the same squared-width average as [WIDTH](WIDTH.md) with exact ideal occupation overlap on each torus.

| N, radius | Cell | M | A | I | Power | Oscillator I |
|---|---|---:|---:|---:|---:|---:|
| [13, 30](star/s30_results.json) | Square | −16.94 | −4.78 | 35.64 ± .57 | 34.67 | 34.83 |
| [13, 30](star/t30_results.json) | Triangle | −23.66 | 2.95 | 35.25 ± .57 | 34.67 | 34.77 |
| [13, 14](star/s14_results.json) | Square | −23.61 | −38.80 | 96.60 ± 1.91 | 95.78 | 97.79 |
| [13, 14](star/t14_results.json) | Triangle | −48.02 | −38.44 | 94.38 ± 2.13 | 95.78 | 97.61 |
| [9, 30](star/s9_results.json) | Square | −15.80 | −12.67 | 36.60 ± .51 | 34.67 | 35.39 |
| [13, 22](star/s22_results.json) | Square | −24.39 | −10.14 | 52.58 ± .84 | 52.42 | 53.34 |
| [13, 22](star/t22_results.json) | Triangle | −36.64 | −4.43 | 54.01 ± .83 | 52.42 | 53.24 |
| [13, 42](star/s42_results.json) | Square | −14.19 | −.02 | 22.21 ± .36 | 22.14 | 21.75 |
| [19, 22](star/t19_results.json) | Triangle | −27.45 | −15.58 | 52.77 ± .88 | 52.42 | 53.18 |

Across the nine admitted cells, $150(10/r_s)^{4/3}$ passed the ±3 point criterion nine times and the oscillator eight. Its triangular 14 miss was 3.23. The square 13 exponent $\log(I_{22}/I_{42})/\log(42/22)$ was **1.333 ± .035**. Over 14 to 30 we find 1.308 ± .033 on the square and 1.292 ± .036 on the triangle. These are finite-range tests of a particular energy contrast. The oscillator's width and spectator terms vary with density, so the apparent exponent is not an exact scaling identity.

The largest singular component accounted for at least 99.85% of the squared Frobenius norm of every admitted shell-response matrix. The unrefitted $(\chi,-\chi,0)$ rule in [SHELL](SHELL.md) gave 3.8–10.5% relative errors. Similar I does not guarantee similar G. At 14 the two G values are 34.19 ± 7.23 and 7.91 ± 7.77.

## Forecasting a new density with the old coordinates

[Density registration 101a291](https://github.com/jjoshua2/open-problems/commit/101a291eb81602ffcfc339399edecf817969c941) · [Direct transport](star_density.py) · [Control variate](star_stein.py) · [Independent checks](star/validation.json)

Let $t=r_{\rm new}/r_{\rm old}$. Keep the nodes, fractional backflow and dimensionless map fixed. The input log change is
$$
D=(\sqrt t-1)U+(t-\sqrt t)C,
$$
where U includes all original Jastrow terms and C is the compact parallel cusp carrier. For each arm let F be its entire amplitude at the destination, recomputing the erfc width. With source score $u=\nabla\log|\Psi_0|$ in dimensionless Cartesian coordinates, map Jacobian J and $L=r_{\rm new}\sqrt{\pi N}$, the target density in input coordinates is proportional to
$$
p=|\Psi_0|^2 e^{2(D+F)}\det J.
$$
Reweight by the last two factors and scale source kinetic and potential by $t^{-2}$ and $t^{-1}$ before including the amplitude and map terms. All estimators use self-normalized finite samples.

**A zero-integral correction.** The direct mixed estimator uses the old input kinetic reference even after this change. For $v=\nabla D$, periodicity gives $\int\nabla\cdot(pv)=0$. The squared wavefunction vanishes at regular nodes. Subtract the following from each local energy in µHa/e, leaving weights unchanged.

$$
\frac{10^6}{2NL^2}\left[\Delta D+
2v\cdot(u+v+\nabla F)+v\cdot\nabla\log\det J\right].
$$

The bracket is precisely $\nabla\cdot(pv)/p$. Its last term can be accumulated by propagating the single direction v through the map and summing directional log-determinant derivatives. Expanding the mixed formula with reference score $u+v$ gives the same subtraction. We [rebuilt](star_verify.py) the destination reference Hessian and all four energies on the first configuration from every chain on all five density paths. Maximum discrepancy was below $1.2\times10^{-10}$ µHa/e. This identity depends on the shared nodes and periodic geometry. Changing determinants would require another analysis.

**A reduced alternative.** Write $C_*=(M,A,I,G)$ and $R=C_*/I$. Fixed ratios predict $I_{\rm osc}R_0$. For the projected tangent, take the derivative of R with respect to log radius by central differences at ±.0001 on the source draws. Replace $R_0$ by $R_0+\log(t)\,hh^T\dot R/2$ with $h=(1,-1,0,0)^T$. The unprojected version retains all of $\dot R$. This choice was motivated by the shell response. It cannot capture an independent change in G.

| Mean absolute error | M,A at 14 | G at 14 | M,A at 22 and 42 | G at 22 and 42 |
|---|---:|---:|---:|---:|
| Fixed ratios | 28.17 | 18.18 | 3.42 | 4.10 |
| Projected slope | 8.80 | 18.18 | 3.00 | 4.10 |
| Full slope | 10.81 | 14.35 | 2.45 | 2.79 |
| Direct reweighting | 41.04 | 50.67 | 2.54 | 3.50 |
| Direct ratios times oscillator | 34.32 | 46.63 | 2.65 | 3.46 |
| Recentered kinetic | 16.03 | 10.64 | **1.87** | **2.21** |

Every row used 13/30 as source on the same geometry. The recentered row at 14 was developed after seeing those destinations. The other density forecasts and all 22/42 rows were frozen before the corresponding draws. Both geometries at 22 and the square at 42 give only six individual costs, sharing two sources. Mean reported individual SE fell from 2.86 to 2.46. On the harder 14 extrapolation it fell from 31.88 to 11.57 despite nominal source ESS above .66. The projected motion prediction missed by less than one on each 14 case, while the triangular amplitude forecast was −8.66 against −38.44 ± 3.82. This method still needs a way to predict the common part of the two costs.

## Representation and validation

[First lock 2f9308b](https://github.com/jjoshua2/open-problems/commit/2f9308b2fec6688f5f1585d23bad0beb2ccda9c3) · [Sampler](star13.py) · [Independent state](star_energy.py) · [Energy bank](star_bank.py) · [Scoring](star_score.py)

All new draws are fully polarized closed shells at Γ. The only checkpoint source is balanced square 26/30_close. Use the existing spin mixture $.75u_{\parallel}+.25u_{\rm anti}-.5C$, averaged backflow and normalized total charge rule. Interpolate the ratio of total charge to RPA linearly in q on the eight original shells and reconstruct the reciprocal residual after subtracting the radial transform. Keep the source support $r_s\sqrt{26\pi}/2$ even when it exceeds the inradius, summing **all** images inside it. This periodization preserves the radial Fourier transform on the reciprocal mesh. The compact carrier gives a radial input slope of 1/3 at every radius. Determinant backflow and the outer map still affect the full directional cusp as discussed in [WAVES](WAVES.md).

A single occupied determinant need not have positive rotational character. A generator of order m permutes the nonzero orbitals in $(N-1)/m$ cycles, each of even length m. Thus its sign is $(-1)^{(N-1)/m}$. The initial check assumed positive sign on the 13-electron square and failed. We corrected the assertion using this derivation before scoring. The wavefunction, predictions, chains and tolerances were unchanged. The 13 square has sign −1 under a quarter turn and the triangle +1 under a sixth turn. All states passed the corrected test, electron exchange, translation, lattice shift, gradient and Ewald checks.

We used 24 chains per ensemble, alternating uniform and .14-compressed starts, 4800 adaptive warmup steps, then 80 retained configurations at stride 64. No spin swaps in a single species, refresh, retries or chain removal. Require movement, rank and folded split R-hat ≤1.05, start and time split discrepancies ≤3 combined SE, weight ESS fraction ≥.15, peak chain mass ≤.25 and negative compression pressure through scale .04. Assess contrasts with the larger of blocking and delete-chain SE, and nonlinear response diagnostics by chain jackknife. [Triangle 7](star/t7_checks.json) passed ordinary mixing but the maximum base pressure was +3.05. Its entire experiment stays rejected. A positive screen alone does not establish collapse. All new 32-step joint comparisons failed admission. Keep the shorter-step results separate.

For physical context see [Gaudoin et al. on RPA and Slater–Jastrow states](https://doi.org/10.1103/PhysRevB.63.115115) and [Kwon et al. on 2D backflow and three-body correlations](https://doi.org/10.1103/PhysRevB.48.12037). The finite-band Gaussian scale and cost projections here are empirical hypotheses.

## Reproduce

Use the [existing environment](MODES.md#replay) in this directory of a full checkout. Run **bash replay_star.sh** to check manifests and rebuild forecasts, contrasts, diagnostics and summaries from the archived arrays. The replay checks recorded validation bounds. For fresh derivatives, pressure, symmetry and independent kinetic checks, run **bash regenerate_star.sh** in a disposable checkout. Append **--sample** to repeat all ten seeded draws. Regeneration overwrites outputs and can change hashes. No compiled objects or transient banks are required in the repository.
