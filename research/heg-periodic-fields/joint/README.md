# How much does coupling buy, and what can masquerade as a nematic?

[Scores and warnings](data/summary.json) · [Wavefunction](evaluator.py) · [Weights](weights.json) · [Previous controls](../response/README.md) · [Replay](replay.sh)

Energy differences are in µHa per electron. Savings are positive. Errors are one Monte Carlo SE conditional on the trial model. Model choice, finite-size bias and repeated comparisons are additional uncertainties. The three experiments use the same [previous checkpoints](../response/data/) from 9c27f19. No trajectory files from the earlier session were available. [start.py](start.py) regenerated all eight initial banks including the original energies and chain errors to better than $10^{-7}$.

## Joint equations from the Rayleigh quotient

Use a normalized real state $\psi$ and $H=-K\nabla^2+V$ in scaled coordinates, $K=5\times10^5/(N r_s^2)$. Let $E=\langle H\rangle$, $L=H\psi/\psi$, $\epsilon=L-E$. Angular brackets below denote integration against $\psi^2$. The signed orbital tangents $\chi_i=\partial_i\psi-\psi\langle\psi|\partial_i\psi\rangle$ include backflow or crystal orbital width. Set $u_i=\chi_i/\psi$, $h_i=(H-E)\chi_i/\psi$. Use the actual derivatives of the **gated** log amplitude, centered to give $F_\alpha$ with $\langle F_\alpha\rangle=0$. In this gauge the linear trial is

$$
\Phi=\psi+\chi^T t+\psi F^T a.
$$

Subtract $E\langle\Phi|\Phi\rangle$ from the numerator. Divide by $1+(t,a)^TS(t,a)$ where $S=\langle (u,F)(u,F)^T\rangle$. The remaining numerator is exactly

$$
2b_n^Tt+2b_a^Ta+t^TMt+2t^TCa+a^TGa,
$$

$$
b_n=\langle u\epsilon\rangle,\quad b_a=\langle F\epsilon\rangle,\quad
M_{ij}=\langle u_i h_j\rangle,\quad C_{i\alpha}=\langle h_i F_\alpha\rangle,
$$

$$
G_{\alpha\beta}=K\langle\nabla F_\alpha\cdot\nabla F_\beta\rangle+
\langle F_\alpha F_\beta\epsilon\rangle.
$$

The last expression follows by integrating $\langle F_\alpha\psi|H-E|F_\beta\psi\rangle$ by parts. For the cross block, Hermiticity moves $H$ onto the signed orbital tangent. This avoids taking amplitude Laplacians for each of 30 features. A formula using only gradients of the *orbital log derivatives* is unsafe at moving nodes. [coupled.py](coupled.py) differences $\psi$ and $H\psi$ with sign, using a dimensionless step 0.0004. The gated feature derivative includes both $g'\nabla F_{\rm raw}$ and $g'' F_{\rm raw}\nabla v$.

For an exact linear-method energy shift $\delta$, replace the block matrix by $A-\delta S$ below, and solve $\delta=b^T(t,a)$ self-consistently. The implementation takes the local quadratic approximation $\delta S=0$ with positive diagonal regularization and subsequent trust limits. Eliminating amplitude gives

$$
\boxed{t=-(M-CG^{-1}C^T)^{-1}(b_n-CG^{-1}b_a),\qquad
a=-G^{-1}(b_a+C^Tt).}
$$

This is exact for the stabilized quadratic. In code the inverses are linear solves. The exact nonlinear energy Hessian includes the additional term $2\langle\partial_{ij}\psi|(H-E)|\psi\rangle$ for the same normalized gauge. For multiplicatively separated orbitals and amplitude its mixed part is $2\langle u_i F_\alpha\epsilon\rangle$. The quadratic used here is a tangent approximation. The simultaneous variational principle has established precedent in [Toulouse and Umrigar (2007)](https://cyrus.lassp.cornell.edu/optimization_of_quantum_monte_carlo_wave_functions_by_energy_minimization).

### Why a better quadratic step can be worse on fresh chains

In a **fixed**, positive definite quadratic model, exact orbital-then-amplitude block minimization propagates amplitude error by $G^{-1}C^TM^{-1}C$. Its largest eigenvalue $\rho$ is the square of the largest singular value of $M^{-1/2}CG^{-1/2}$. A joint solve cancels this iteration error in one step. In the associated whitened orbital direction it also multiplies gradient error by $1/(1-\rho)$ relative to a blocked solve. For $\rho=0.90$ that is 10. This identifies a measurable reason to regularize joint directions selectively. It gives a sensitivity bound in the fitted quadratic, not an empirical noise multiplier or a proof of the cause of any one loss.

The maximum across three rounds reached 0.975 for TRI64/30 (about 40-fold sensitivity in one direction) and 0.948 on 74. It was 0.541 on the 30 crystal. At the third TRI64/30 step the model forecast 17.35 savings, while withheld chains measured a **loss** of 2.88 ± 1.38. That round required an extra stabilizer. The original alternating method is already an implicit regularizer. A practical follow-up is a continuous shrinkage of each Schur correction using variance across independent chains, with the shrinkage chosen on training chains alone.

### Matched experiment

Three rounds from the same initial parameters and the same initial samples as [alternate.py](../response/alternate.py). Both used six fluid orbital directions (eight in 3D), or one crystal width, and 30 residual amplitude coefficients. Same numbers of chains, saves, orbital derivative configurations and rounds. Different update algorithms, damping and fresh streams. Wall time is not matched. Both leave older amplitude coefficients frozen. This tests movement of nodes within this parameterization. A change of nodal topology has not been demonstrated.

[bridge2.py](bridge2.py) compares the two *final* checkpoints on new endpoint chains with equal mixture weights. A logistic bridge estimates the normalization ratio again in each delete-one-chain jackknife. The half column uses an equal signed superposition of separately normalized endpoint wavefunctions. It requires two evaluations. Crystal rows here use pinned states.

| Trial | Joint saving over alternating | Half superposition saving over alternating | Maximum $\rho$ |
|---|---:|---:|---:|
| TRI64 fluid 30, initial comparison | −2.31 ± 0.78 | −0.04 ± 0.42 | .975 |
| TRI64 fluid 30, independent repeat | −0.67 ± 0.67 | +0.83 ± 0.32 | same |
| TRI64 fluid 32 | −2.57 ± 0.39 | −0.61 ± 0.19 | .896 |
| TRI64 crystal 30 | +0.61 ± 0.26 | +0.47 ± 0.13 | .541 |
| TRI64 crystal 32 | +0.09 ± 0.20 | +0.25 ± 0.10 | .600 |
| Square 74/30 | −0.56 ± 0.28 | −0.04 ± 0.14 | .948 |
| Square 114/30 | +0.51 ± 0.47 | +0.63 ± 0.24 | .896 |
| Cube 54/90 fluid | −0.24 ± 0.22 | +0.18 ± 0.11 | .863 |
| Cube 54/90 crystal | −0.09 ± 0.09 | +0.05 ± 0.05 | .846 |

The first 30 fluid comparison failed the start split at −4.76 SE. The separate 24-chain repeat with 4,400 burn and stride seven passed the checks. The 74 and 54 fluid alternating endpoints had kinetic discrepancies of 2.19 and 2.36 SE. The 54 crystal alternating endpoint had a 2.66 SE time split. See [all flags](data/summary.json), including the original starts. Separate one-sided reweighting and parameter averaging in [assess.py](assess.py) are secondary diagnostics. Keep alternating as the default. The modest gain on the 30 crystal needs confirmation after momentum projection.


## A transferable Gaussian after subtracting what is already represented

The current parents have multi-radial charge and spin dipoles, quadrupoles, and global smooth log-amplitude gates. The bare exponential on a small SJ state is a different control. We screened the suggested torus Gaussian at widths 0.90, 1.00 and 1.15 and both global and local nonlinearities. Width one is a convenient common choice, with no claim of a universal optimum. See [gauss.py](gauss.py) and [gaussian.cpp](gaussian.cpp).

For scaled Cartesian displacements $d$, let $k=2\pi/L$, $v=1-\cos(kd)$ component by component, $t_6=\sum_b(v_b+v_b^2/6+2v_b^3/45)/k^2$ and $h=\nabla t_6\exp(-2t_6)$. Define

$$
Z=\sum_i\left(\left|\sum_{j\ne i}h_{ij}\right|^2-\sum_{j\ne i}|h_{ij}|^2\right).
$$

Take the 30 previous **raw** pair, dipole and quadrupole features $P$. With the kinetic matrix $G$, the reduced equation is

$$
w=(G_{PP}+\eta\,\mathrm{diag}\,G_{PP})^{-1}G_{PZ},\qquad
\lambda=-\frac{b_Z-w^Tb_P}{(1+\eta)G_{ZZ}-w^TG_{PZ}},\qquad
\Delta\log|\psi|=\operatorname{asinh}\{\lambda[(Z-w^TP)-N\bar z]\}.
$$

Here $\eta=0.012$ and $\bar z$ is the training mean of the residual per electron. In [transfer.py](transfer.py) subtracting the two coefficient vectors with and without $Z$ computes this same direction by block elimination. Neither the full 30-parameter refit nor its noise is added to the final state. The subtraction uses the regularized metric and need not be exactly orthogonal under the unregularized metric. The coefficients came from the first half of the original q banks, before alternating. We froze them and applied the correction on top of the *alternating endpoints*. The 74 vector and offset per particle transfer unchanged to 114. The 3D fluid uses a separate projection. A global asinh is a finite-cell stabilizer. It does not factorize across independent subsystems.

| Alternating parent | Raw Gaussian alone, fitted scalar | Projected forward | Projected reverse | Equal mean | Direct energy of new candidate |
|---|---:|---:|---:|---:|---:|
| Square 74/30 | −6.45 ± 0.53 | +1.98 ± 0.14 | +2.01 ± 0.16 | **+1.99 ± 0.11** | −31892.09 ± 1.25 |
| Square 114/30 | −6.55 ± 0.53 | +1.57 ± 0.15 | +1.88 ± 0.14 | **+1.72 ± 0.10** | −31874.91 ± 1.51 |
| Cube 54/90 | −4.15 ± 0.27 | +1.67 ± 0.16 | +1.86 ± 0.13 | **+1.76 ± 0.10** | −8461.27 ± 0.62 |

Raw 114 uses its own fitted scalar 0.823. Its transferred projected model uses the 74 scalar 0.740 plus the compensating terms. The 54 scalar was 1.338. Forward and reverse independently integrate the positive multiplier with the identity $E_{\rm new}=\langle e^{2v}(L+K|\nabla v|^2)\rangle/\langle e^{2v}\rangle$, then reverse $v$ on newly sampled candidates. Directional ESS fractions were 0.94–0.99 before autocorrelation. Direct absolute energies have larger uncertainties than paired differences. All three new candidates pass the two-SE start, time and kinetic checks. Keep the two parent kinetic warnings above. This is internal research, without independent JAX or leaderboard validation.

The fixed per-center asinh with $\lambda=2,s=5$ cost 50.46 ± 3.32 at 74, 58.73 ± 4.18 at 114 and 8.15 ± 0.84 at 54 on the earlier q banks. It did reduce uniform stress. The largest absolute log change in 256 uniform 114-electron trials fell from 38.14 (linear) to 11.17 (local) or 4.33 (global). Per-center saturation is additive over disconnected neighborhoods when the centering is fixed. Moving one electron changes terms centered at other electrons too. A further Gaussian spin dipole gave no clear benefit on the fitted fluid controls. Refitting an already-present quadrupole block tests residual gradients and cannot decide whether removing the original block is safe.

### Backflow

[flow.py](flow.py) adds $\alpha \sum_j u_{ij}(1-t_{ij})_+^3(t_{ij}-2/(d+1))$ with $u=d/3$, $t=|u|^2$ to the existing orbital coordinates. The Gaussian residual remains at the original positions. At 54/90, $\alpha=-0.10$ saved 0.428 ± 0.044 versus the corrected model. A sweep gave savings at −0.50 of 1.16 ± 0.29 and 1.35 ± 0.19 on two separate banks. At −0.65 the corresponding values were 1.17 ± 0.39 and 1.43 ± 0.26. The wide minimum is a good direct-sampling target. These are correlated screens on the existing two banks with occasional sign changes. No Gaussian-plus-extra-backflow record is claimed. At 114/30 the −0.10 step measured 0.00 ± 0.17. At −0.05 on 114, one bank gave +0.286 ± 0.085 while the second gave −0.021 ± 0.142. The 74 banks gave +0.032 ± 0.120 and +0.012 ± 0.110. Keep this change out of the square models.

### Portable test

Place [evaluator.py](evaluator.py) with [weights.json](weights.json). The complete real wavefunction takes Cartesian bohr coordinates with the spin-up block first. For the parent, substitute `alt114_30` or `alt74_30`.

```python
from evaluator import make_square
model = make_square("g114_30")   # or g74_30
sign, logabs = model(x_bohr)
```

[increment.py](increment.py) supplies linear-cost single-electron updates for the additional log residual, with [moves.py](../response/moves.py) on the import path. [Reference checks](data/reference.json) compared 180 trial moves, including rejections, with errors below $2\times10^{-14}$. NumPy signs and absolute logs on the two direct square samples agreed with C++ to $5\times10^{-12}$. Native analytic gradients and full Laplacians were also independently differenced with and without the additional backflow. The square weights omit the backflow sweep.

## Testing alternatives between fluid and crystal

We compared states in the same triangular N=64 half-twisted cell. In [phase.py](phase.py) $A$ and $B$ are the two reflected products of backflow determinants with a tied frontier pair in both spin blocks. The lower occupied span is closed under the reflection $R$ about $-\pi/6$. The candidate is

$$
\Psi_\pm(X)=A(X) f(X)\ \pm\ B(X) f(RX).
$$

$f$ is a real linear combination of a constant, the real and imaginary parts of charge and spin twofold bond sums and a charge sixfold sum, their three squared moduli, and three charge and three spin peak strengths. The radial weights are specified in [modes.cpp](modes.cpp). This allows orientational deformation without imposing a lattice. The separately centered, stabilized parity solves used eight of 16 chains at 32 and were frozen on the other eight and all chains at 30, 31 and 33. Coefficients can change relative determinant weights and therefore the nodes. These trial families do not span all possible intermediate phases.

The $A^2+B^2$ sampling measure can be obtained by reflection from A samples for invariant observables. Use signed wavefunctions throughout. For each ordered product of components $\psi_i f_i,\psi_j f_j$, the energy integral after integration by parts has integrand

$$
\psi_i\psi_j\left[f_i f_j L_j+K\nabla f_i\cdot\nabla f_j+
 K f_i \nabla f_j\cdot(\nabla\log|\psi_i|-\nabla\log|\psi_j|)\right].
$$

Summing both orders gives the Hermitian form. A first direct implementation missed the factor two in $-K(\Delta f_j+2\nabla f_j\cdot\nabla\log|\psi_j|)$. A zero-mean identity failed. Those estimates were discarded. All final tables come from the independent integrated expression. The corrected direct estimator agrees for the full odd/even families within 1.3 paired SE in every density. Reflection, sign and derivative checks are archived.

On the crystal side [anisotropy.py](anisotropy.py) replaces scalar localization $aI$ with $aI+b(2ee^T-I)$ for $e=(1/2,\sqrt{3}/2)$ along a same-spin row, keeping the smooth cutoff. The determinant remains antisymmetric. Reweight both endpoints of the signed zero-momentum projection at common shifts. The comparison below uses $b=-0.09$ with fixed $a$. The positive sign was unfavorable at all four densities. These are screens. Full energy differences include projection, which changes when the orbitals change.

| $r_s$ | Odd pair saving vs fluid | Odd + all terms vs fluid | Even + all terms vs fluid | Row spreading saving vs crystal | Projected isotropic crystal minus fluid |
|---|---:|---:|---:|---:|---:|
| 30 | −0.78 ± 0.63 | −1.64 ± 0.75 | −0.43 ± 0.80 | +0.97 ± 0.45 | +3.71 ± 2.74 |
| 31 | −0.09 ± 0.50 | −1.19 ± 0.57 | −0.72 ± 0.75 | −0.29 ± 0.36 | +1.06 ± 2.13 |
| 32 | +1.25 ± 0.79 | +0.70 ± 0.78 | −2.29 ± 1.01 | +1.07 ± 0.22 | −2.29 ± 2.12 |
| 33 | +0.00 ± 0.38 | −0.33 ± 0.50 | −0.65 ± 0.66 | +0.32 ± 0.31 | −7.76 ± 1.70 |

The last column uses all new samples, independent of the previous report. At 33 there was a −2.88 SE kinetic split in the fluid and a 2.10 SE time split in the crystal. The small gains from relaxing the crystal should not be interpreted as a new phase. No candidate convincingly beat both endpoints.


## A boundary-condition control for the spin signal

Define an intensive complex bond variable in scaled Cartesian coordinates, with no hard nearest-neighbor ranking,

$$
Q_2^s=\frac{1}{N}\sum_{i<j}s_i s_j\, w(r_{ij})\,e^{2i(\theta_{ij}+\pi/6)},\qquad
w(r)=\frac{r^2}{1.8^2}\left[\frac{(1-r^2/R^2)_+}{0.75}\right]^3,\quad R=3.6 .
$$

The charge version replaces the spin product by one. The imaginary component is odd under the reflection exchanging A and B. A parity eigenstate therefore has zero mean for that component. Within their two-state subspace its **off-diagonal** matrix element $q$ can be large. If the trial parity gap is $\Delta$, a field $-h\,\mathrm{Im}\,Q_2^s$ in the per-particle Hamiltonian gives

$$
E_-(h)=\tfrac12(E_{\rm even}+E_{\rm odd})-\tfrac12\sqrt{\Delta^2+4h^2 |q|^2}.
$$

Even a finite two-state system can respond strongly at small $|\Delta|$. At 32, using all 16 chains for this parameter-free observable, $\Delta=1.10\pm1.15$ and $q=-0.07552\pm0.00410$. The charge value was $0.00011\pm0.00026$. The denominator is unresolved. Dividing by the estimated gap to report a susceptibility would be unreliable.

### Exact free control

For the unpolarized sea with identical occupied sets $K$ and cell area $\Omega$, the direct term integrates to zero. The identical-spin exchange hole gives, for either charge or spin,

$$
Q_{\rm free}=-\frac{1}{N\Omega}\sum_{k,k'\in K}\widetilde w_2(k-k').
$$

Here $\widetilde w_2$ includes the complex angular factor. For $p=k-k'$, $z=R|p|$, the angular integration supplies $-2\pi e^{2i(\arg p+\pi/6)}$ and the radial integral is

$$
\int_0^R r\, w(r)J_2(|p|r)\,dr
=\frac{48 R^4}{1.8^2(0.75)^3}\frac{J_6(z)}{z^4}.
$$

The value at zero is zero. The Bessel expression follows by integrating the cubic cutoff by parts three times. Independent quadrature in [field.py](field.py) matches the [closed form](sizes.py) to better than $10^{-12}$ at 64. Assumes full disk support within the shortest half-period.

TRI64 with the chosen frontier occupation gives $Q_{\rm free}=-0.017371-0.019906i$. The interacting, unprojected fluid's reflection-pooled imaginary component at 32 is $-0.07552\pm0.00410$. The ratio gives an empirical amplification $3.794\pm0.206$. The corresponding 30, 31 and 33 imaginary components were −0.07083, −0.07239 and −0.07358 with SEs of 0.00333, 0.00452 and 0.00503. The amplification is defined for this observable and family. There is no claim of a universal spin susceptibility.

### A larger cell with a switchable bias

[cells.py](cells.py) enumerates triangular supercells with a complete occupied frontier at a real half-twist. Filtering on shortest translation preserves at least 90% of the compact triangular reference length at that area. At 120 electrons the integer cell rows $(10,0),(-10,12)$ in the primitive triangular basis admit three stripe directions. Choosing the half twist on the first vector gives a free bias of 0.000260, about 102 times smaller than the chosen 64-electron magnitude. Changing only the twist varies the complex bias in the **same cell**.

[twists.py](twists.py) transfers the 64/32 alternating parent to 120 without retraining, changes occupied momenta, and scales the two extensive centering constants by 120/64. The new kernel samples the trial probability for observables only. It does not compute energies at 120. The three twists have no partially occupied frontier. Each row averages two direct 16-chain runs, 512 saves, burn 2400 and stride 5. The notation 10 means antiperiodic on the first vector, periodic on the second. The table uses the two initial runs per twist and keeps the longer repeat separate.

| Twist | $3.794\,Q_{\rm free}$, real and imaginary | Measured real | Measured imaginary | Charge Bragg strength |
|---|---|---:|---:|---:|
| 10 | −0.00031, +0.00094 | −0.00186 ± 0.00352 | −0.00241 ± 0.00243 | 1.357 ± 0.012 |
| 11 | +0.01780, −0.04394 | +0.02303 ± 0.00357 | −0.04022 ± 0.00243 | 1.344 ± 0.011 |
| 01 | +0.00865, +0.02361 | +0.00534 ± 0.00295 | +0.02674 ± 0.00341 | 1.368 ± 0.014 |

The factor was computed from 64 alone. This is exploratory cross-size testing. The 10 and first 11 measurements were seen before specifying this comparison. The factor was fixed before inspecting 01 and the second 11. Including the factor's uncertainty, the largest component discrepancy is 1.42 SE. The six comparisons share that factor. Both 11 runs flagged a Bragg start difference, and individual charge components flagged time or start differences. The [longer independent 11 repeat](data/twist11_147101000.json) with 24 chains, burn 6000, 640 saves and stride seven passed all five start and time checks. It gave spin $(+0.02097\pm0.00239,-0.04251\pm0.00256)$ and Bragg $1.361\pm0.010$.

The 120-electron signal can be made small or reversed by varying only occupations through the boundary twist. The data favor amplified exchange anisotropy as an explanation of this particular *mean*. They leave open a strongly enhanced response, spontaneous order with orientational averaging, and other correlations. A better test of spontaneous nematicity would use the low-bias 10 cell plus several sizes, the connected long-distance tensor correlation and finite-field response as $h\to0$, with matched energy optimization and twists. No thermodynamic conclusion follows from the 120-electron observable alone. For context see the [unified 2DEG variational study](https://arxiv.org/abs/2405.19397).

## Reproduction and remaining limits

Use a disposable checkout at `research/heg-periodic-fields` with Python, NumPy, SciPy, C++17 and OpenMP. [replay.sh](replay.sh) rebuilds the native pieces and runs the stages using the archived response parameters. [summarize.py](summarize.py) and [forecast.py](forecast.py) also work with the JSON files alone. F, C denote N=64 fluid and crystal, S denotes square size, B and X denote cubic N=54 fluid and crystal. The data directory contains per-run seeds, coefficients, energy checks, transfer fits, mode screens, and cross checks. The analyses were executed in stages. No full clean serial replay, independent leaderboard checks or PR edits were performed.

