# Lattice motion and total-spin projection

[Pairing identity and faster estimator](pairing.md) · [Backflow and JAX](backflow.md) · [Two-twist data](data/summary.json) · [Replay](replay.sh)

**At 128 electrons and $r_s=32$ the singlet crystal comes within $3.109\pm.030$ µHa/e of its fully polarized parent.** The earlier spin motion alone cost $4.731\pm.010$ on these crystalline nodes. Training the spin motion to follow lattice displacements saved $1.622\pm.022$ on paired configurations. The new state lies $.96\pm.99$ below the projected stripe on central estimates. Their ordering is unresolved. The polarized crystal remains lowest in this 2D comparison.

## A spin angle that follows the lattice

Use scaled coordinates. Apply the [four compact pair maps](../spinsector/README.md) to get $Y_i$. For a half star of $h$ Bragg vectors in dimension $d$, define

$$
 v_i=\sum_{G\in *+}\frac{q\cdot G}{G^2}\operatorname{Im}
 \left[e^{iG\cdot Y_i}\frac1N\sum_j e^{-iG\cdot Y_j}\right],
 \qquad \theta_i=q\cdot Y_i+\lambda v_i.
$$

This uses no assignment of electrons to sites. Its value costs $O(hN)$ after the local maps. Common translations cancel from $v$. At perfect lattice positions the differential is $dv_i=(h/d)q\cdot(dY_i-d\bar Y)$ since the sum of unit dyadics is $(h/d)I$. So $\lambda=-d/h$ cancels all relative first-order angle changes there. The remaining common spin rotation disappears under singlet projection. For fluctuating positions the exact minimizer of the unprojected derivative trace is

$$
 \lambda_*=-\frac{\langle \nabla(q\cdot Y):\nabla v\rangle}{\langle\|\nabla v\|_F^2\rangle}.
$$

For $Y=X$ the numerator before the minus sign reduces on each sample to $\sum_G(q\cdot G)^2(|\rho_G|^2-N)/(NG^2)$. This connects the driving term directly to excess Bragg weight. After local motion one must retain the Jacobian. The denominator and the spin projector both matter.

[Joint training](jointlock.py) eliminated this scalar inside each step varying 16 local weights on 40 configurations from the first eight 64-electron crystal chains. The fitted value was −.960. The trace divided by $Nq^2$ was .2728 in training and .2796 on [held-out chains](data/train1.json). The held-out 64 spin cost fell by 3.67 ± .11 to 6.86 ± .13. Applied unchanged at 128, this single star beat a [four-star correction](lock.py) on the old frozen local maps by about .048 in the mean. No 128 fit. The 3D trial used the same equations, a separate four-step fit and the six-vector half star of (110). Training used 40 configurations from a separate two-sublattice crystal. The fitted 3D value was −.645.

The spin function is the total-spin-zero projection of the product of real half-angle spinors. It commutes with common translation so both projections can be combined. With the signed translation weight $a$, corresponding weighted kinetic kernel $b$, $W=B^\dagger B$, $T=\|\nabla B\|^2$, and $K=5\cdot10^5/(Nr_s^2)$, use

$$
 E=\frac{\langle (a V+b)W+KaT\rangle}{\langle aW\rangle}.
$$

[Implementation](double.py) includes the extra spin-norm derivative for density transfer. The normalized factor $B/\sqrt W$ leaves the spatial distribution unchanged and adds $K(T/W-|\nabla\log W|^2/4)\ge0$ pointwise. All these trials retain every polarized spatial zero. The normalized cost at 128 is 3.115. The limiting issue is the restriction on spatial nodes.

## What happens between 30 and 33?

Two 128 twists, 12 chains × 352 samples per parent and two translation draws per configuration. The winding exchanges twists 10 and 11. Equal means compare the same twist set. Errors are chain jackknife sampling errors. Positive differences favor the new crystal. The other densities use fixed spatial nodes transported from 32 and share its samples. See [inherited split warnings](../spinsector/README.md).

| $r_s$ | Singlet crystal | Cost vs polarized crystal | Polarized fluid minus new | Singlet fluid minus new | Stripe minus new |
|---|---:|---:|---:|---:|---:|
| 30 | −31893.89 ± 1.07 | 3.617 ± .033 | .99 ± 1.68 | 6.81 ± 1.69 | .91 ± 1.26 |
| 31 | −30943.63 ± .94 | 3.350 ± .031 | 3.98 ± 1.52 | 9.41 ± 1.53 | .97 ± 1.10 |
| **32 direct** | **−30048.96 ± .83** | **3.109 ± .030** | **6.66 ± 1.41** | **11.73 ± 1.41** | **.96 ± .99** |
| 33 | −29205.12 ± .74 | 2.891 ± .028 | 9.08 ± 1.31 | 13.82 ± 1.32 | .91 ± .90 |

The [same unit correction](contrast.py) at $\lambda=-1$ on the old local maps saved 1.438 ± .015 on the crystal and cost .0885 ± .0045 on the polarized fluid. The long-wave spin peak is imposed in both. At 32 the two singlets have $S_s(q)/N$ near .175 despite their different spatial order.

A [positions-only check](data/positions.json) applied the same Jacobian diagnostic to pinned and fluid configurations, without assuming polarized nodes for balanced data. The fractional trace decrease in units of $Nq^2$ was +.1230 ± .0017 and +.1158 ± .0019 on the two crystals. Independent balanced fluid banks at 30, 31, 32 and 33 gave −.00937, −.01020, −.00955 and −.01037 (SE .00033–.00039), repeated at −.01002 ± .00038 with spin swaps at 32. No crossover toward this particular crystal occurs within those fluid states. This diagnostic favors order aligned with the chosen cell.

[Higher derivatives](skew.py) of the [endpoint interpolation](../competition/phase.md) also distinguish a change of ensemble from a change of path. For centered endpoint log ratio $D$, moments $\mu_j$ and observable $A$, use $a_n=\operatorname{cov}(A,D^n)-\sum_{j=1}^{n-1}\binom nj\mu_j a_{n-j}$. Subtract each Taylor term's own endpoint line before the middle contrast. In units of $10^{-6}$ the 1–2 band has second, third and fourth contributions 93.060, −.0345 and .1879. In 2–3 they are 14.754, .0109 and .1689. Sixth order reproduces the [interpolation](data/skewbase.json) within .00002 across all five observables. The distinct path discrepancies +2.047 and −3.759 survive. [Swap check](data/skewswap.json). No intermediate phase follows from these results.

## A matched test of spin wavevector

[Paired tests](orderprobe.py) change the imposed wavevector, keeping the spatial parent and angle transport fixed. Both spins and translations are projected. Values are extra energy relative to the corresponding polarized spatial state, with the sampling errors of paired differences. High and low windings have identical final boundary signs except for 64 where they are symmetry related. Costs at 128 average both twists.

| Cell | Long | High | High pattern |
|---|---:|---:|---|
| [64 triangle](data/probeWCfm32.json) | 6.79 ± .11 | 82.74 ± 3.03 | stripe |
| [108 triangle](data/probehexWCfm0.json) | 17.48 ± .39 | 157.99 ± 3.54 | 120 degrees |
| [128 A](data/probeLWCfm0.json) and [B](data/probeLWCfm1.json) | 3.07 ± .05 | 99.52 ± 2.33 | stripe |
| [54 BCC](data/probebcc54.json) | 2.39 ± .08 | 10.22 ± .60 | Néel |

At 108 and 54 the high vector is exactly $3q$. The unprojected trace must multiply by nine because all angles depend linearly on $q$. The projected residual high minus nine times low was +.692 ± .152 in 108 and −11.30 ± .57 in BCC. The second angular harmonic squared was .0036 and .870 respectively. [Balanced collinearity](pairing.md) suppresses the derivative after projection. These results concern the cost within a frozen trial, not a physical dispersion relation. The much lower independent stripe shows why relaxing the spatial zeros matters.

## Three dimensions and the commensurate spiral

[Polarized BCC54](bcc.py) used twist 100. The body-center translation permutes nine six-cycles and wraps nine sites along x. The two minus signs cancel. Integrate over a primitive BCC cell for the polarized parent and a conventional cube for the two-sublattice parent. A preliminary conventional-cell proposal for the polarized crystal wasted samples on a second overlap peak, with ESS fraction .111 versus .954 after folding. The winding along x returns the singlet to Gamma. Full [spin results](data/bccspin.json) on 16 × 560 new samples at 90 gave bare, local and locked costs 14.801 ± .021, 5.015 ± .044 and 2.442 ± .051. Changing the spin state also changes the parent twist. The saving between the two singlets is 2.573 ± .017. Even so, −8450.95 ± .54 trails the [independently optimized two-sublattice Gamma crystal](data/movefX90.json) at −8462.95 ± .27 by 12.00 ± .60. The former received only three spatial fits. The latter fixes spin component only.

At 108 the earlier complex localized spiral uses a different determinant. For a real Hamiltonian and real boundary signs its energy is the norm-weighted average for real and imaginary parts. They cannot both lose in expectation. [Pinned test](data/splithexspiral1.json) included the imaginary local kinetic term. Re lost 1.75 ± .97, Im gained 1.67 ± .87, with real norm fraction .487. Matching the smooth pair slopes at scaled distance 1 in a 16-coefficient refit saved [.75 ± .17](data/slopehexspiral0.json) on the inherited spiral and [.25 ± .22](data/slopehexspiral1.json) after refitting, while costing [.60 ± .13](data/slopehexstripe0.json) on the stripe. Held-out reweighting and modest ESS limit this comparison.

The next nodal test should release opposite-spin spatial zeros in a spin-pure localized state. Use the [one-axis surrogate](pairing.md) to screen spin motion and full projection to evaluate it. The low-wavevector and crystal results here are finite-cell variational comparisons. No transition density is estimated.

Run [replay.sh](replay.sh) from the research root with prior banks or pass --parents. Compiled libraries and raw configurations are rebuilt locally.
