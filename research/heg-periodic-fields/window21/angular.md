# Angular amplitude in the 21-electron square

Initial result before the independent candidate confirmation. Energies and costs use µHa per electron. Coordinates $X=R/r_s$. The [held-out samples](data/parentBase.json) of the FP64 refit are at −32062.487 ± 0.152. The [carried initialization](data/carryBase.json) was at −31479.61 ± 6.02. Exclude training traces and pilots. These are native estimates. See [the probe and failed reduced score](replay.md).

For $\psi'=e^U\psi$, differentiation gives
$$E'_L=E_L-K\left(\Delta_X U+2\nabla_X\log|\psi|\cdot\nabla_X U+|\nabla_X U|^2\right),\qquad K=\frac{5\cdot10^5}{Nr_s^2}.$$
Integrating the divergence of $|\psi|^2 e^{2U}\nabla U$ on the torus gives the exact energy ratio
$$E'=\frac{\langle e^{2U}(E_L+K|\nabla U|^2)\rangle}{\langle e^{2U}\rangle}.$$
It extends to separate sampling guides by including the inverse guide weight. Here measured $b=\operatorname{Cov}(F,E_L)$ and $G=K\langle\nabla F\nabla F^T\rangle$ in scaled coordinates predict the energy change $2b^Tt+t^TGt$ for $U=F^Tt$. This omits changes of the energy covariance at second order. We apply the finite ratio after the nonlinear caps.

The first test transferred both bounded fields from the triangular fluid [without refitting](plan.md). Restore the background for 21 particles and multiply the offsets by 21/128. The support condition $4a<L$ holds. Use two independent force samples, separate metric draws and a common trajectory deletion for all variants. One amplitude unit is a multiplier of the fitted log field. Positive gain means a lower energy.

| Log field at unit strength | Paired gain | Chain SE |
|---|---:|---:|
| 128 wide, unchanged | −4.990 | .028 |
| 128 inner and mixed, unchanged | −2.591 | .018 |
| Both unchanged | −9.230 | .045 |
| Both with a two-coefficient refit | .00053 | .00020 |
| 16 selected terms | .0292 | .0020 |
| 64 selected terms | .0568 | .0032 |
| Refit wide | .0676 | .0038 |
| Refit short | .0509 | .0035 |
| Both refit, separate products | .0946 | .0055 |
| Both refit, mixed products | .1063 | .0060 |
| Mixed at lower damping | .1046 | .0071 |

Source [step estimates](data/angmean.json), [contrasts](data/angpaired.json) and [fits](data/angfit.json). Parent draws use seeds 21030100–104. Sets 0–1 supply the forces and set 2 the metric. Sets 3–4 screen the 33 variants. Both unchanged fields have nearly vanishing alignment and still pay a gradient cost of 9.064 ± .024 under the parent. The off-diagonal part is large. Estimated raw-field coefficients −.00122 and −.01091 give an effectively null update. The criterion transfers better than the coefficients here, but changing the background parent as well as the geometry confounds a pure size effect.

At fixed damping .03, mixing the environments buys .0116 by point estimate. Lowering the damping to .003 changes the mixed result by only .00164 ± .00145. Freeze the .03 mixed model at unit strength. For confirmation, use **only** sets 5–6 and new target chains 21033000 and 21033001. Keep the full local estimate separate from the low-noise contrast. Sample both density laws even though positive multipliers preserve nodes. The parent and tilted formulas coincide in expectation. The difference is a check on sampling and derivatives. Guided kinetic consistency takes priority because the direct squared-gradient estimator can have infinite variance at a simple node.
