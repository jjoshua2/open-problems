# Independent Wide measurements at 128/31

**The 597-feature scalar correction saved 6.354 ± .079 µHa/e on the Flex fluid and 3.968 ± .078 on the Flex crystal on new trajectories.** The savings are paired estimates on the new distributions. The same model gave 6.271 ± .027 and 3.992 ± .022 on the held-out original paths with ordinary translations. Both tests support a large gain without moving a single node. These fully polarized research cells have two final twists and a triangular torus.

[Fit protocol](wide.md) · [Fresh tests](wide-verify.md) · [G fit](data/wideG.json) · [C fit](data/wideC.json) · [Evaluator](widerun.py) · [Signed point checks](data/wideActual.json)

## Decomposition using the same parent

Each row is a separate fit or paired contrast on A5–8 using the bounded translation proposal. Positive µHa/e means an improvement. [Tables, maximum block errors and checks](data/wideScore.json)

| Fit or paired contrast | G | C |
|---|---:|---:|
| Density over Flex, nonlinear radial control | .310 ± .004 | .200 ± .004 |
| Full over Flex, previous 151 terms | 3.688 ± .019 | 2.353 ± .017 |
| Triad over Flex, includes third radial channel | 5.569 ± .026 | 3.490 ± .022 |
| Wide over Flex | 6.271 ± .027 | 3.982 ± .025 |
| Wide over Full | 2.582 ± .012 | 1.630 ± .013 |
| Wide over Triad | .702 ± .006 | .492 ± .006 |
| Wide over Density | 5.960 ± .026 | 3.782 ± .025 |

The contribution of the extra angular subspace is large even with fourth-degree **density-only** products available. The fourth-degree angular products help both phases independently of the radial extension. The fitted coefficients and trust radii also change in these comparisons. This test cannot assign a unique energy to a given physical interaction or particle count.

The G A510 step split for Wide savings was +.361 ± .114. The C A610 bounded increment over Full had a time split of −.147 ± .048. Conventional C A611 and A710 have large parent weights. The early and late bounded contrasts separately favor Wide in both phases. The bounded G minus C gap is −2.314 ± .102, with largest block .104. Ordinary weights give −2.348 ± .096.

## Fresh Wide energies

Twelve paths per job, 4,096 retained points per path, equal contributions of each sampler and final twist. Total 1,179,648 retained points. Direct means HMC plus a symmetric Gaussian move with the actual target. Guide means HMC with the identical proposal and gradient-enhanced target, corrected analytically. MALA used independent crowded starts, two step scales and a seven-step stride. The signed local energies include the derivatives of the new amplitude. The absolute errors below are chain SEs in µHa/e. Each gap has a separate maximum block error.

| Sampler or set | Fluid | Crystal | G minus C | Gap block |
|---|---:|---:|---:|---:|
| Direct | −30962.919 ± .141 | −30960.744 ± .153 | −2.175 ± .208 | .222 |
| Guide | −30963.232 ± .154 | −30960.600 ± .152 | −2.632 ± .216 | .213 |
| MALA | −30962.968 ± .130 | −30960.699 ± .159 | −2.269 ± .205 | .210 |
| [First set](data/widePool012.json) | −30963.057 ± .123 | −30960.535 ± .143 | −2.522 ± .189 | .184 |
| [Repeat](data/widePool345.json) | −30963.023 ± .108 | −30960.827 ± .106 | −2.195 ± .151 | .167 |
| [Combined](data/widePool012345.json) | −30963.040 ± .082 | −30960.681 ± .089 | **−2.359 ± .121** | .122 |

At 10 the difference is −2.632 ± .178 and at 11 it is −2.086 ± .164. Both twists favor the fluid in all six panels. The average first-star charge power is .01189 ± .00002 for G and .07141 ± .00011 for C. These are finite variational comparisons. Fresh confirmation used other laws and paths with the same native implementation, supplemented by independent signed finite differences. No official verifier, separate codebase or thermodynamic conclusion is implied.

The fresh local-energy gains over Full are 2.619 ± .068 and 1.622 ± .070. The integration-by-parts estimate on the same draws gives 2.597 ± .020 and 1.671 ± .017. The mean discrepancies are −.022 ± .067 and +.048 ± .068. Even the weakest individual gain over Full exceeds three chain and block errors. The conditional guide B values are −1.94 ± 3.05 and −4.74 ± 3.12. Raw MALA B for G appears positive (+7.92 ± 2.19), subject to the divergent-variance issue. The first triplet has no flagged job. The second retains G410 balance time, G511 energy start, C310 price-gain and gain-vs-Flex start, and C311 balance start warnings. These justify caution on the last decimal even with a stable sign.

For local energy the 24 jobs have integrated correlation times 1.60–3.00, about 28–82 effective observations per wall second, minimum signed weight ESS fraction .614, mean sign at least .988, maximum weight relative to the mean 54.85 or less and at most 16 consecutive unchanged charge steps. The signed ratio influence variance ranges from 1,599 to 2,511 (µHa/e)². Individual unweighted endpoint energies can be enormous near zeros. Review [the largest raw variance](data/wideC411.json) before interpreting unweighted quantities. No trajectory was trimmed.
