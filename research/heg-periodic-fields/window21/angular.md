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

## Fresh confirmation

The frozen field passed on all four new samples. Parent-only gain .10325 ± .00457 and target-only gain .09919 ± .00477 agree. On target draws the parent ratio uses the inverse weight, including the guide when present. The combined gain is **.10122 ± .00330**, maximum blocked SE .00342. The start difference is +.01395 ± .00657 and the time difference −.00025 ± .00640. The 33-way screen is excluded from this number.

The new chains' full local energy is −32062.752 ± .134. The parent-only chains give −32062.234 ± .135. Their difference .518 ± .191 is much noisier and larger than the matched gain. The two parent estimates from the disjoint sets differ by .355 ± .196. The target full local energy minus the tilted gradient-cost estimate is −.0634 ± .0595. Use the paired result for the angular improvement. Do not subtract it from a separately measured number to advertise a direct absolute measurement. The guided target's kinetic difference is +21.19 ± 8.92. The direct kinetic check is much less robust in the nodal tails. [All ratios](data/mixResult.json), [direct](data/mixNew0.json), [guided](data/mixNew1.json), [finite differences](data/mixcheck.json). The mixed field remains a research trial.

## What a verifier slope buys

The largest reproducible three-wave signal we followed was the near-equilateral closed reciprocal triangle with integer determinant 23 and squared lengths 25, 26, 29. Its derivative per training standard deviation of the log correction was +3.05 ± .38 and +3.43 ± .50 on test chains of the two verifier cards. These diagnostics are exploratory. We used different trajectories for the variational test.

For $u+v+w=0$, define $R(q)=\sum_i \exp(iq\cdot X_i)$ and
$$T=N^{-3/2}\big[\operatorname{Re}(R(u)R(v)R(w))-\sum_{q=u,v,w}|R(q)|^2+2N\big].$$
Inclusion-exclusion leaves three distinct electron indices. Each surviving summand is therefore an eigenfunction of the full coordinate Laplacian with eigenvalue $-(|u|^2+|v|^2+|w|^2)$. This fails for the raw product. Likewise $|R(q)|^2-N$ has eigenvalue $-2|q|^2$. For each slot $u$ the derivative on particle $j$ is
$$-u N^{-3/2}\,\operatorname{Im}\{e^{iu\cdot X_j}[R(v)R(w)-2R(u)^*]\}.$$
Sum the three slots. Tying equal length triples can tie distinct square symmetry orbits. We use the same grouping as the diagnostic.

[Tests](data/triadfit.json) matched all five diagnostic features to 3e−15, the whole 100-field gradient to 9e−12 and the traces to 5.5e−8. The fit and validation trajectories are the same splits as for angular selection, independent of the verifier. [Held-out gains](data/triadscores.json) are .00242 ± .00040 for the area-23 triangle alone, −.00002 ± .00011 for area 19, .02287 ± .00205 for pair shells, .01316 ± .00115 for all triangles alone and .03071 ± .00229 jointly. The incremental triangular contribution .00784 ± .00096 used common chain deletions. These are finite-ratio estimates. There is no independent direct trial for these spectral fits. The best single triangle needs only .0015 standard deviation in log amplitude. A slope several standard errors from zero need not yield a material improvement. This diagnostic does not identify crystalline order.
