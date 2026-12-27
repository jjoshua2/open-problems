# Joint residuals of the matched R0/R1 forecasts

Post-hoc research summary for X-heg-cross-motion. From the HEG research root, with NumPy installed, run

~~~bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 18 python3 motion/residuals.py
~~~

[residuals.py](residuals.py) reads the four existing frozen and scored JSON files from the [primary analysis](forecast.md) and [bounded sensitivity](forecast_bound.md). It checks the freeze hashes and shared input manifests and writes `motion/data/residualsR0R1.json` once. It uses no raw configurations and performs no fitting. Resource estimate is one CPU thread, seconds and under 0.5 GiB RAM.

**Failed primary overlap.** The conventional crystal translation estimator at 64/30, R1, twist 11 had a weight ESS fraction of 0.00238 and maximum relative weight about 6411. This endpoint enters the two 64-electron residuals and the 64-electron root of `linearQ`, `logDensity` and `frozen30`. Retain those results as diagnostics. `frozen33` uses the other anchor. Bounded shifts were applied to every cell after seeing the failure. Both estimates reuse configurations. A bounded shift weight still permits large kinetic tails.

## How to read the table

Let $D=E_G-E_C$ be the equal-twist fluid minus crystal gap in µHa/e. A positive residual $d=D_{\rm observed}-D_{\rm forecast}$ means the observed gap favors the crystal more than predicted. The four entries per law follow 64/31, 64/32, 128/31, 128/32. Each pair is an estimate and chain SE, conditional on the trained trials. Uncertainty includes sampling the endpoints. The JSON also gives marginal maximum block SEs.

For each estimator the full `chainCov` follows `names`, with the four cells grouped by law. The summary checks that the scored residual covariance equals the frozen prediction covariance plus the same four independent target variances in **every** pair of law blocks. This preserves shared endpoints, the measured kinetic and total energy covariance and reuse of each interior observation. The `128minus64` residuals in the source files are exact contrasts of these rows and would add no independent information.

For a law with four-cell covariance $C$, report $\chi^2=d^T C^+d$ and the numerical rank, retaining eigenvalues above $10^{-10}$ times the largest. This diagnostic would have approximately the reported rank in degrees of freedom for Gaussian errors with known covariance and a correct fixed prediction law. The covariance is estimated and the primary overlap failed. Small differences between these correlated statistics cannot select a law. There is no pooled 16-test significance claim.

`crossingRs` preserves frozen in-range roots with delta-method chain errors and the original status for unavailable roots. The predicted difference is $r_*(128)-r_*(64)$ only when both roots pass the source guards. Its SE combines the two independent size errors in quadrature. Shared draws preclude using that rule to compare laws or estimators. A finite-size zero of this trial gap cannot establish thermodynamic melting or an intermediate phase.
