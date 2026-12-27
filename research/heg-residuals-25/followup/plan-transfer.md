# Confirm the wider 3D model on two unused seeds

Fit from #51 seeds 510251, 510253–510257. The 510260–510263 ensembles already
served the initial charge test. They are exploratory for the larger model.
Freeze model "both" in transfer3.json now. Two further independent seeds
510270 collective and 510271 single, 64 chains × 1536 draws × 14 moves, are
reserved for confirmation. Use all completed chains, without training.

Primary comparison is "both" against #51. Use the paired gradient-cost
estimator and corroborate with local energy. Require two chain errors
and the same sign in each family. Compare with the frozen two-triple
correction as well. These are relative energies only.

In the fit, the charge and spin coefficients near |h| = 5 (K10) have
nearly equal and opposite values. With rho_c = rho_up + rho_down and
rho_s = rho_up − rho_down, this difference singles out unlike-spin pairs.
Test this prediction by dropping the K10 opposite-spin component while
holding the sum fixed, and vice versa. Repeat over all five high-frequency
knots as a secondary check. Test the earlier mixed-spin triple separately.
No assertion of a spin phase, transfer of numerical coefficients to
another density or extension to the thermodynamic limit.
