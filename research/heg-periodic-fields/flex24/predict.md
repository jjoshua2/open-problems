# Test the local fit across all eight Refit cells

Fixed before reading angular increments on the R panel. The [Flex fit](angular.md), A5–8 checks and [other chains at 31](other.py) are known. The [Refit uncorrected gaps](../motion/README.md) are known. The question is how much energy the correction saves on these cells. No new phase decision will be based solely on these recycled paths.

## A parameter rule and an energy rule

Carry the fluid and crystal coefficients **separately** to their corresponding polarized Refit at every N = 64, 128 and rs = 30 to 33. Keep the same scaled range in triangular spacings, center with c N / 128, retain each original rate, and apply [Small and Full](step.md) unchanged. Use no density-dependent prefactor on J. Score on R0 and R1 separately, and collect the independent R2 check at 64/30. Use signed bounded projection as primary because of the known conventional weight failure there. Retain both shift estimators. Require positive paired savings by three chain and maximum block errors on both R0 and R1 to call a successful transfer in a cell and phase. These are conditional on the existing trials and their sampling. Preserve flags and splits.

Forecast the **Small** gain, phase by phase, before scoring. In fixed scaled coordinates, if the two normalized variational states do not depend on rs, their difference in µHa/e is a sum of kinetic and electrostatic contributions with known powers. Let Δ = Flex minus Small on A5–8 and ΔT its kinetic part, from the same ratio samples including the gradient price. At r = rs, use

    a = 31 / r
    gain(r) = a Δ + a(a − 1) ΔT.

The exact fixed-state identity becomes a hypothesis about *different* parents here. Assume this change per particle is size independent. Compare a constant prediction Δ. Use chain covariance for the two terms and fresh R chain errors for each residual. A5–8 and R draws are independent conditional on the fits. Different residuals reuse the same forecast. The tests at 30, 32 and 33 are the density holdouts. Other paths already suggested that the increment at 31 is similar across parents. Report the errors without selecting the best rule on the targets.

## Consequences for the crossing

For each step and size form the fluid minus projected crystal difference D. At the endpoints 30 and 33 compute the zero of the line interpolating Q(r) = r² D(r). Report it only as a finite trial crossing. Compare the two middle cells against this line. Use covariance of differences before and after the correction on the same draws. A disagreement measures changes in the fitted states or residual sampling effects beyond a fixed-state model. No thermodynamic extrapolation from two sizes.
