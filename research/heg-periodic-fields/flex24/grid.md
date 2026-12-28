# Frozen angular moments at 64 and 128

Transferred Wide from Flex 128/31 to Refit without retraining. The parent changes at every density and also at 128/31. Each entry uses R0 and R1 only. These **paired reweighting** tests reuse previous trajectories at both twists. [Protocol](wide-carry.md) · [Predictions](data/widePredicted.json) · [Code](widecarry.py) · [Machine results and flags](data/wideGrid.json)

## Energies

All in µHa/e, bounded signed projection, equal final twists. D = fluid G minus crystal C. Errors are one delete-chain SE. The last column gives the largest block SE for the equal-twist gap.

| N | rs | G | C | D 10 | D 11 | D both | Block |
|---:|---:|---:|---:|---:|---:|---:|---:|
|64|30|−31929.660 ± .155|−31926.458 ± .163|−3.464 ± .331|−2.940 ± .305|−3.202 ± .225|.214|
|64|31|−30975.062 ± .126|−30974.079 ± .154|−1.232 ± .296|−.735 ± .265|−.983 ± .199|.209|
|64|32|−30076.837 ± .116|−30077.617 ± .117|+.951 ± .231|+.609 ± .235|+.780 ± .165|.194|
|64|33|−29229.703 ± .137|−29232.699 ± .129|+2.920 ± .286|+3.072 ± .244|+2.996 ± .188|.178|
|128|30|−31916.696 ± .113|−31912.005 ± .094|−4.734 ± .204|−4.649 ± .213|−4.691 ± .147|.155|
|128|31|−30962.762 ± .117|−30960.249 ± .107|−2.577 ± .206|−2.450 ± .240|−2.514 ± .158|.149|
|128|32|−30064.905 ± .076|−30064.332 ± .101|−.657 ± .171|−.490 ± .185|−.573 ± .126|.138|
|128|33|−29218.692 ± .098|−29219.733 ± .076|+.754 ± .165|+1.328 ± .186|+1.041 ± .124|.133|

R2 on 64/30 gives −3.307 ± .304. The original extreme conventional translation-weight observation remains excluded from these bounded estimates by the choice of a different proposal for **all** jobs. No individual point was trimmed. Fifteen jobs have at least one split or diagnostic warning. At 128/32 the G R010 parent start split and C R010 energy time split need particular care. Use the [fresh test](at32.md) as a separate check. Sign reversals under more flexible trials matter.

The endpoint Q = r²D line crosses zero at 31.407 ± .070 and 32.365 ± .062. The respective shifts from Refit are +1.030 ± .048 and +1.314 ± .049, and from Full +.473 ± .024 and +.547 ± .024. Errors use the paired chain covariance of the three gaps on the same endpoints. The 31/32 residuals in µHa/e are −.116 ± .253 and −.406 ± .222 at 64, +.022 ± .189 and +.063 ± .160 at 128. The two Wide crossings differ by .958 ± .094 in density radius. These are trial crossings in different simulation cells. Two sizes do not establish the thermodynamic limit. At 32 the cells actually select opposite phases.

## Which equation transferred?

The fitted ratio of Wide to Full savings on the Flex A5–8 panel is 1.7001 ± .0035 for G and 1.6928 ± .0058 for C. Test the [frozen proportional rule](wide-carry.md) on the different Refit families. Residuals below are observed minus predicted. Treat them as correlated across targets. The uncertainty includes the calibration and the covariance of the two savings on each target.

| N | rs | G saved | C saved | G residual | C residual |
|---:|---:|---:|---:|---:|---:|
|64|30|6.120 ± .043|3.859 ± .041|+.176 ± .025|+.032 ± .023|
|64|31|6.180 ± .046|3.760 ± .038|+.069 ± .025|+.021 ± .021|
|64|32|6.189 ± .049|3.727 ± .033|−.015 ± .024|+.037 ± .020|
|64|33|6.020 ± .039|3.606 ± .044|−.006 ± .022|+.033 ± .022|
|128|30|6.425 ± .051|4.078 ± .031|−.046 ± .030|+.004 ± .024|
|128|31|6.376 ± .044|4.011 ± .042|−.029 ± .029|−.025 ± .022|
|128|32|6.305 ± .040|3.864 ± .038|−.125 ± .027|−.044 ± .023|
|128|33|6.240 ± .042|3.686 ± .031|−.208 ± .027|−.052 ± .020|

Proportional savings are useful to roughly .05 on the crystals. The rule fails quantitatively on the fluid, in opposite directions at 64/30 and 128/33. A constant gain also fails, for instance the crystal at 64/33 saves 3.606 ± .044 versus the calibration 3.982 ± .025. Transfer the local parameters and measure the result when sub-.1 accuracy matters.

## What kind of order survives?

S(q)/N means squared modulus of the mean particle phase. The first-star average at rs = 32 is .02452 ± .00018 in G64 and .01206 ± .00011 in G128, almost exactly inverse size. In C it is .08635 ± .00081 and .07611 ± .00042. The corresponding off-star background falls roughly in half in **both** trials. At the common physical wavevector G₂/4 the respective G values are .00106 ± .00002 and .00054 ± .00001. The C values are .00106 ± .00002 and .00053 ± .00001. The minimum shell changes with size and falls from about .00035 to .00009. The correlated crystal still has a strong first-star response even though its low-q charge power is close to the fluid. Wide increases crystal first-star power by .00371 ± .00019 and .00380 ± .00014 relative to Refit. For G those changes are +.00048 ± .00006 and +.00023 ± .00004.

The global m = 6 squared bond moment in the fluid falls from .00901 ± .00012 to .00445 ± .00006. For the crystal it falls from .01680 ± .00038 to .01260 ± .00019. For center separations 5.6 to 6.4, connected m = 2 moments are small and negative in both phases. At 128 their values are −.00015 ± .00002 in G and −.00019 ± .00003 in C. The m = 6 correlation over that shell in C128 changes from +.00137 ± .00022 raw to −.00422 ± .00018 after the different-chain mean subtraction. On the outermost 7.8 to 9.2 shell the connected m = 6 estimates are +.00005 ± .00009 in G and +.00084 ± .00012 in C. These are correlations of disjoint local bond neighborhoods. [Definitions](../grid/order.md) · [128/32 C R010 example](data/umxC128r32R010.json).

All these states are fully polarized. The spin power for longitudinal labels +1 equals charge power. A connected spin-only disjoint-bond quadrupole at fixed labels vanishes in the polarized product spin state. The m = 2 statistic above concerns directions in real space. With two competing states and this finite-size dependence the data give no independent evidence of a third phase.
