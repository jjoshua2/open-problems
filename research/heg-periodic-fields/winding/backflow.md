# Which pieces actually move the energy?

[Square evaluator](rtrial.py) · [Appended parameters](data/rweights.json) · [Bridge](bridge_r.py) · [Ablations](ablate.py) · [Native and JAX checks](verify_r.py)

Use the earlier [spinsector](../spinsector/crowding.md) parents including scalar crowding. Here $G,R,P$ are summed vector fields from [portable.py](../lowq/portable.py), with radial factors $e^{-t},te^{-t},(3.5/(1+2.5r))^2/r$, $r^2=t+.09$. The squared torus distance $t$ approaches the squared separation locally. The displacement acts on Slater coordinates. The amplitude uses its own unchanged field definitions. Energies are µHa/e. Positive gains mean lower energy.

## The 3D displacement simplifies

The [54/90 mixed trial](data/ablatedirectslopeB90.json) uses coefficients $(-.1011616,.1312664,.0037931)$. Its first two terms have their zero at $\sqrt t=.877872$. They do not have a zero at .82 in this convention. Removing one term with amplitude held fixed cost the following on 12 × 464 guide samples.

| Removed | Cost | With Hermiticity control |
|---|---:|---:|
| G | .375 ± .166 | .543 ± .156 |
| R | 1.340 ± .198 | 1.047 ± .232 |
| P | .008 ± .012 | −.002 ± .009 |

On the [actual torus samples](data/normB90.json) the ratio of squared P displacement to squared full displacement is .00616 per bond, .00473 after neighbor summation. Cross terms prevent interpretation as additive fractions. A continuum norm with a different radial measure cannot decide the energy. Retain P in the amplitude. Omitting it only from the backflow has little cost at this accuracy. The GR refit with compensation cost .0057 ± .0032. These are correlated screens.

## A single R term in 2D

Use the older nodal gradient and Schur complement with .08 times the diagonal raw metric, restricted to the requested direction, followed by a factor .85 and the stored linear amplitude response. Training directions were determined upstream. [74](data/ablatemixS74.json) and [114](data/ablateslopeS114.json) each screened six variants including $(t-.49)e^{-t}$. Only the R trial was sampled directly here. The sign-changing alternative lost .068 ± .058 and .128 ± .062 relative to R on those respective R samples. Doubling the sign-changing step lost .480 ± .188 relative to the 114 parent on its own bank.

| Cell | R coefficient | Forward gain | Reverse gain | Both banks | Both with control |
|---|---:|---:|---:|---:|---:|
| [74/30](data/bridgemixS74.json) | .038363 | .312 ± .136 | −.065 ± .140 | .128 ± .098 | .095 ± .081 |
| [114/30](data/bridgeslopeS114.json) | .048425 | .110 ± .115 | .434 ± .163 | .285 ± .100 | .267 ± .094 |

The [independent 114 repeat](data/confirmR114.json), 12 chains × 528 saves following 3900 burn steps, found **.337 ± .162** (.368 ± .268 with control), balance $6.53\pm15.39$, time and group splits below .16 SE. Direct R energy was −31893.05 ± 1.48 versus −31893.00 ± 1.47 on the [first R run](data/newRslopeS114.json). The earlier independent parent estimate was lower at −31896.70 ± 1.47. Absolute errors swamp the paired effect. Use the repeat as a modest confirmation of the candidate, with a longer independent test before a record claim. [74](data/newRmixS74.json) remains unresolved.

For the symmetric bridge normalize $1/(c+T_{\rm JF})$ within each bank and give the banks equal mass. With signed ratio $r=\Psi_R/\Psi_0$, solve $\langle b\rangle=1/2$ for $z>0$, $b=r^2/(z+r^2)$. Then $a=1-b$ and the gain is $2\langle a E_0-b E_R\rangle$. The second estimate adds $2\langle {\rm sign}(r)\sqrt{ab}(E_R-E_0)\rangle$, zero in the population by Hermiticity. Re-solve after deleting each chain and add independent stratum variances. Overlaps are .99924 and .99809. The same banks underlie the forward, reverse and bridge entries.

For Grok, import rtrial.make_square(n, xp) from the paths in [replay.sh](replay.sh), with n=114 first. Inputs are in bohr at 30 with spin-up first. The optional hook in joint/evaluator.py leaves all existing calls unchanged. [74](data/adRmixS74.json) and [114](data/adRslopeS114.json) each agree with native sign and log derivatives on three configurations, maximum kinetic difference below $1.8\,10^{-11}$ µHa/e. Incremental checks cover the outer amplitude only. An electron move changes several determinant rows through backflow.
