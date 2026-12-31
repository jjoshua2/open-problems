# Polarized fluid and floating crystal at radius 33

[New direct comparison](shortC.md) · [Longer repeat commands](next.md). With shared coefficients at 128 the fresh gap is −.760 ± .559 µHa/e. Crystal twist 11 has time and start warnings. The sign differs from the better sampled Local comparison below and neither establishes an ordering at 128.

**Follow-up.** [Sharing the final amplitude coefficients across sizes](share.md) lowered energy in all four trials on two held-out banks. This small paired improvement leaves the phase comparison below unchanged.

The [twist comparison](twist.md) locates most of the original 128 response in the fluid. At 64 a lattice rotation connects the two boundary conditions. [Fresh independent fluid chains](fresh.md) missed the three-error confirmation threshold for sharing and did not reproduce the energy split. The Bragg power difference did repeat.

![Energy gaps by twist, paired boundary response and savings from the shared coefficients](comparison.svg)

Run `bash dilation33/confirm.sh` from the research root for the [compact checks](confirm.sh) on the 33 data and the figure. The measurement commands and limitations are in the individual notes.

**At 64 electrons the crystal wins. At 128 the ordering is unresolved.** These are fresh variational Monte Carlo estimates for triangular tori with all spins up. Use the two final twists with equal mass. Energies, kinetic terms and changes are in µHa per electron. A positive gap means the fluid is higher. These cells have no QMBL row.

## Direct measurements after matched refitting

| N | Twist | Fluid | Translated crystal | Fluid minus crystal | Largest block SE of gap |
|---:|---|---:|---:|---:|---:|
| 64 | 10 | −29232.105 ± .200 | −29233.913 ± .198 | +1.808 ± .282 | .305 |
| 64 | 11 | −29231.741 ± .220 | −29233.607 ± .208 | +1.866 ± .303 | .314 |
| 64 | Both | −29231.923 ± .149 | −29233.760 ± .144 | **+1.837 ± .207** | .216 |
| 128 | 10 | −29221.391 ± .165 | −29221.221 ± .147 | −.170 ± .222 | .240 |
| 128 | 11 | −29220.333 ± .176 | −29220.987 ± .159 | +.654 ± .243 | .239 |
| 128 | Both | −29220.862 ± .121 | −29221.104 ± .112 | **+.242 ± .164** | .169 |

The [plan](plan.md) precedes sampling. The [reduction](data/study.json) contains all chain, block and autocorrelation estimates, first/second half and start contrasts, weight summaries and warnings. Independent repetitions 0 and 1 used the parent gradient guide. Repetition 2 used ordinary sampling. For each of eight phase, size and twist combinations, average independent ratios across the three runs with equal weights. Chain errors are conditional on the frozen parameters. Largest block means the largest SE over common widths 8 to 2048. Never pool twists by sample weight. The ordinary and guide estimates separately give +1.453 ± .379 and +2.029 ± .246 at 64, +.302 ± .247 and +.212 ± .213 at 128.

Omitting any single chain leaves the 64 gap between 1.775 and 1.878, the 128 gap between .193 and .280. Neither reverses. Uniform minus ordered gap contrasts were −.204 ± .420 and +.210 ± .332. Early minus late gave +.110 ± .440 and −.427 ± .333. The 128 twist contrast (11 minus 10) is .824 ± .329. Only the smaller cell clears the three-error criteria. The comparison has no independent spin competition or thermodynamic extrapolation.

## Which improvement transferred?

Both density-33 parents came from the [matched grid refits](../motion/data/panelR0R1.md). They have separate historical training. Only the new incremental optimization budgets match. Keep the [31-selected angular update](../range12/target.md) fixed and change the underlying parent from 32 to 33 to make Carry. Add one new, bounded 2060-coefficient field per size and phase to make Local. Fit both twists together, independently by phase. These amplitude steps keep the parent nodes. The underlying parent change may move them.

| N | Trial | Fluid | Crystal | Gap |
|---:|---|---:|---:|---:|
| 64 | [Frozen 32 dilation](../range12/data/forecast.json) | −29231.542 ± .248 | −29233.072 ± .258 | +1.530 ± .358 |
| 64 | Carry at 33 | −29231.815 ± .131 | −29233.373 ± .131 | +1.558 ± .186 |
| 128 | Frozen 32 dilation | −29220.197 ± .205 | −29220.605 ± .244 | +.409 ± .319 |
| 128 | Carry at 33 | −29220.755 ± .102 | −29220.479 ± .099 | −.276 ± .142 |

Carry includes the two guide training batches and the untouched ordinary batch. Dilation reuses 32 chains, including the covariance of T and V. It changes only the Hamiltonian, leaving a cusp mismatch. The independent Local gaps differ from this forecast by +.307 ± .413 at 64 and −.167 ± .359 at 128. The sign change between the 128 Carry and Local point estimates should not be used to infer that the fluid gained less. Carry includes training chains and the fluctuations of independent absolute energies are large compared with the corrections.

### Relaxing the parent

The [two-sided bridge](bridge.md) compares the 32 donor with Carry 0 on both sampling laws at the same 33 Hamiltonian. The metric denominators include each state's own guide at all three translation anchors and its own wrapped shift proposal. The [discrete signed test](data/discrete.json) has exact gain 11/9, reproduced to 4.5e−13. Losing the signs reverses it to −2.930. Endpoint overlaps and BAR overlap are distinct. The former ranged from .9954 to .9988, the latter above .99.

| N | Phase | Raw saving | Signed kinetic null | Saving minus null |
|---:|---|---:|---:|---:|
| 64 | Fluid | .254 ± .047 | .005 ± .043 | .249 ± .016 |
| 64 | Crystal | .145 ± .061 | −.030 ± .051 | .176 ± .027 |
| 128 | Fluid | .382 ± .055 | .048 ± .051 | .333 ± .026 |
| 128 | Crystal | .315 ± .053 | .042 ± .050 | .273 ± .025 |

The diagnostic difference in savings is .073 ± .032 at 64 and .060 ± .036 at 128. The improvement mostly cancels in the gap. Keep the [64 fluid twist-10 balance warnings](data/dilate64G10.json) and [128 donor time warning](data/dilate128G10.json). The bridge shares both the 32 forecast and Carry 0 observations. Do not add its error in quadrature to either.

### Refitting the amplitude

Each fit uses 163840 force draws in two independent groups and 512 separate metric configurations. The first two columns of estimates below were fixed before measuring Carry 2. The forward estimate on Carry 2 and the reverse estimate on Local have disjoint paths. Positive values save energy.

| N | Phase | Predicted by split metric | Naive training | Holdout scalar only | Holdout full | Reverse raw | Reverse with gradient price |
|---:|---|---:|---:|---:|---:|---:|---:|
| 64 | [G](data/fit64G.json) | .168 | .313 | .0054 ± .0024 | .1357 ± .0102 | .174 ± .034 | .1401 ± .0060 |
| 64 | [C](data/fit64C.json) | .158 | .292 | .0027 ± .0014 | .1344 ± .0115 | .141 ± .043 | .1193 ± .0050 |
| 128 | [G](data/fit128G.json) | .171 | .344 | .0122 ± .0041 | .1620 ± .0120 | .117 ± .030 | .1725 ± .0076 |
| 128 | [C](data/fit128C.json) | .117 | .262 | .0011 ± .0004 | .1031 ± .0092 | .103 ± .023 | .0954 ± .0052 |

For the added log field U and scaled coordinates X, the exact cost term is $P=10^6 |\nabla_X U|^2/(2Nr_s^2)$. On Carry average $E_{\rm carry}+P$ with $w\exp(2U)$ for the Local prediction. On Local subtract the ordinary sampled $E_{\rm local}$ from the reverse-tilted Carry energy for the raw change. The price check substitutes $E_{\rm carry}+P$ on Local for that second term. This uses integration by parts and preserves covariance in the gain. The **absolute** comparison above uses ordinary local energies.

The scalar control was weak and had start warnings in both 64 twist-10 holdouts and a time warning at 128 C10. The full update gave .059 ± .015 more saving in the fluid at 128 on the holdout, and .077 ± .009 on the independent reverse price check. The latter was .064 ± .016 ordinary and .084 ± .011 guided. The analogous 64 figures were .001 ± .015 and .021 ± .008. All four forward and reverse price gains agree within 1.3 SE. The largest absolute discrepancy was the 128 crystal, −.591 ± .210 relative to its forward prediction. Retain this 2.8 SE fluctuation. Forward and reverse gains do not establish a .01 absolute energy error.

## Structure and melting

Use $P(q)=|\rho_q/N|^2=S(q)/N$. The lowest common wavevector has label (2,1) on both tori and equals $(2G_1+G_2)/8$ in primitive reciprocal coordinates. Divide by 33 for inverse bohr. The individual minima are different. [Every sixteenth draw](structure.py) gives a matched subset with signed weights, 18,432 configurations per phase and size. Connected bond products use disjoint neighborhoods of radius 2.4 and subtract the axis expectation using independent chains.

| N | Trial | P(min) | P(common) | P(Bragg) | Distinct star triplet excess | Connected quadrupole at 5.6–6.4 |
|---:|---|---:|---:|---:|---:|---:|
| 64 | G | .000339 | .000815 ± .000007 | .024996 ± .000092 | .000301 ± .000021 | −.000144 ± .000019 |
| 64 | C | .000339 | .000811 ± .000007 | .090549 ± .000340 | .021147 ± .000160 | −.000193 ± .000025 |
| 128 | G | .000089 | .000409 ± .000003 | .012218 ± .000053 | .000061 ± .000007 | −.000129 ± .000016 |
| 128 | C | .000088 | .000415 ± .000003 | .079921 ± .000214 | .019690 ± .000089 | −.000188 ± .000015 |

The free exchange control has P(common) .003906 at 64 and .002075 at 128. Free P(Bragg) is .015462 at 64 and .007690 or .007731 at 128 depending on twist. Its distinct first-star triplet vanishes. The excess uses tilted closed triangles matched in mean squared wavevector. At 128 the sixfold axis term at 5.6–6.4 is .006465 ± .000078 in C but .000012 ± .000002 in G. The connected sixfold correlator oscillates and decays. From 4.8–5.6 to 5.6–6.4 to 7.8–9.2 it runs +.00275, −.00168, +.00012 for G and +.00511, −.00451, +.00089 for C. Subtracting the axis term removes a large part of pinned orientational order.

At fixed common q, N times the power stays near .052 for both states. At the Bragg vector it stays near 1.6 in the fluid but grows from 5.8 to 10.2 in the crystal. The new field slightly **reduces** crystal power by .000465 ± .000013 at 64 and .000120 ± .000010 at 128. These signatures distinguish the two families even where their energies are close. Neither two cells nor this fixed fully polarized sector can locate melting or identify an intermediate phase.

[Checks, limitations and resources](checks.md) · [Replay](replay.md) · [Machine-readable panels](data/study.json) · [Time and pins](data/cost.json)
