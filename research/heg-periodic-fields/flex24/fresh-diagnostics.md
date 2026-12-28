# Fresh angular states, tail sampling and order

The [31 comparison](wide-results.md) and [32 comparison](at32-results.md) use the same angular fit over different parents. This is a post hoc analysis of their **existing** paths. The averages in the primary tests remain unchanged.

## Kinetic balance without assuming it

For the fully polarized fluid let $p$ be the normalized squared amplitude of Wide and $q_i=|\nabla_X\log|\Psi_i||^2$ on scaled coordinates $X=R/r_s$. The two direct dynamics (HMC and MALA) sample p. The guide samples $pF/Z$ with $F=1+q_0/(3N)$ computed from the **parent** before adding Wide. Set $D=2/3$ and use equal mass per sampler. Brackets denote this mixture. Use

$$
u=\frac{2Z}{2Z+F},\qquad \langle u\rangle=D,\qquad
\widehat A=\langle u A\rangle/D,\qquad
B=T-\frac{500000}{N r_s^2}q_{\rm Wide}.
$$

The expression for u is the conditional probability of a direct draw given X. At the root, $\widehat F=Z$. This identity cannot be used to replace $q_{\rm Wide}$. Estimate $B$ from its sampled values. At a regular node shared by the two amplitudes, $F$ grows as the inverse squared distance and $uB$ is bounded. The unmodified direct B can have infinite variance. Rare large kinetic events can be missing from direct paths even with many samples.

For block and lag checks, define $h=\langle u(1-u)\rangle$. Vary the empirical weights at fixed sampler masses and differentiate the root in $\log Z$. Its change per unit mass is $-(u-D)/h$ up to centering. The influence for the physical estimate is

$$
I_A=\frac{u(A-\widehat A)}{D}
-\frac{u-D}{h}\frac{\langle u(1-u)(A-\widehat A)\rangle}{D}.
$$

Take autocovariances within each sampler, combine the independent contributions with weight 1/3, and compare with whole-chain deletions that refit the root. In each deletion keep mass 1/3 in **each** sampler. Use roots per triplet and twist and average the four estimates per density. For the secondary common-law test, multiply the usual sampling weights by $1/(1+F)$, normalize separately within each sampler and compare. All now target the same tilted distribution proportional to $p/(1+F)$. Its kinetic residual need not vanish.

[Implementation](widebalance.py) · [All results, synthetic unequal-mass check and derivative test](data/widebalance.json) · [Earlier two-law derivation](nodal.md)

| $r_s$ | E, µHa/e | B, µHa/e | Largest block SE on B | B even − odd | B first − last half | $10^4 P(q_{\rm Wide}/N>30)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 31 | −30963.044 ± .082 | +1.09 ± 1.70 | 1.64 | −7.58 ± 3.19 | −3.89 ± 2.98 | 1.898 ± .181 |
| 32 | −30064.834 ± .095 | +1.67 ± 1.52 | 1.59 | +.45 ± 2.96 | +.63 ± 3.27 | 2.327 ± .226 |

The even and odd start groups are broad and narrow in HMC, crowded and dispersed in MALA. The 31 start contrast is a warning. Twist 11 alone gives +4.31 ± 2.71 and +3.68 ± 1.90 in B. The estimated $Z$ values are 2.45932 ± .00080 and 2.48071 ± .00073. Overlap $h/[D(1-D)]$ exceeds .996 in every job group. The direct HMC minus guided kinetic difference at 31 under the tilted law is +3.53 ± 1.76. None of the corresponding tilted E differences exceeds 1.5 chain errors at either density. Agreement in the bulk has limited power in the far tail.

## Does the charge signature survive?

[Order analysis](onpath.py) on every 64th draw with the actual signed weights. Each row uses 9,216 observations on 144 independent chains. The full paths have 589,824 draws per phase and density. The smallest thinned ESS fraction is .275 in the 32 crystal, versus .587 in the 31 crystal. Use the all-draw Bragg estimates in the primary comparisons for greater precision. The table uses the same subset throughout. Errors are one chain SE.

| State | First star | Off-star | $G_2/4$ | $q_{\min}$ | Global bond power, m=6 |
|---|---:|---:|---:|---:|---:|
| 31 fluid | .01179 ± .00007 | .01135 ± .00001 | .000545 ± .000005 | .000091 ± .000001 | .00442 ± .00005 |
| 31 crystal | .07130 ± .00037 | .00988 ± .00002 | .000538 ± .000007 | .000093 ± .000001 | .01153 ± .00013 |
| 32 fluid | .01200 ± .00007 | .01141 ± .00001 | .000532 ± .000005 | .000091 ± .000001 | .00442 ± .00005 |
| 32 crystal | .07595 ± .00033 | .00985 ± .00002 | .000528 ± .000007 | .000090 ± .000001 | .01256 ± .00014 |

The first four columns are charge powers $S(q)/N$. Both twists separate the 32 states at the star, with .01159 and .01241 for G versus .07561 and .07629 for C. The two states are close at small q. Over the 5.6–6.4 shell the connected disjoint real-space bond harmonic m=2 is −.000115 ± .000020 in G and −.000124 ± .000022 in C at 32. On the outer 7.8–9.2 shell the m=6 connected correlations are −.000016 ± .000067 and +.000734 ± .000083. The corresponding 31 outer values are +.000076 ± .000062 and +.000807 ± .000093. The latter contrast is consistent with persistent crystal alignment on the finite torus. There is no independent spin signature in this fully polarized sector. Compare [definitions](../grid/order.md), [all shells and twists](data/onpath.json) and [the R size comparison](grid.md).

## Do repeated samples explain the Langevin warning?

[Run-length diagnostic](wideholds.py) · [Observations, deletion errors and step splits](data/wideholds.json). Post hoc on the fluid trajectories. The threshold is squared log gradient per particle above 30 in the **new** state. Count adjacent exactly equal high-gradient values within each saved chain as a single visit for this diagnostic only. This is a proxy for a rejected sequence. Neither the energy nor the probability estimator drops repeats. The guide counts are raw before weighting. Its probabilities below include the correction.

| $r_s$ | Sampler | Saved above 30 | Distinct runs | Chains hit, out of 48 | Longest run | $10^4 P$ |
|---:|---|---:|---:|---:|---:|---:|
|31|Direct HMC|46|34|27|4|2.340 ± .452|
|31|Guided HMC|492|257|48|9|1.924 ± .210|
|31|MALA|20|9|8|8|1.017 ± .483|
|32|Direct HMC|54|31|23|7|2.747 ± .602|
|32|Guided HMC|514|265|48|8|2.345 ± .259|
|32|MALA|29|8|7|16|1.475 ± .852|

At 32 twist 10 the five high-gradient MALA samples came in four runs on three chains out of 24. MALA minus guide occupancy in units of $10^{-4}$ is **−1.889 ± .514** (max block .484). At 11, 24 MALA samples came in just four runs. A single run contributes 16 of them. This is evidence against relying on MALA for a tail diagnostic at this budget. The four MALA runs at 10 are too few to take that nominal significance literally.

For a fixed center $E_*=-30065$ at 32, measure the contribution of $1_{q/N>30}(E-E_*)$. At twist 10 it differs by −.008 ± .008 µHa/e between MALA and guide. At 11 the difference is −.121 ± .102. At 31 the analogous calculation around −30963 gives −.001 ± .015 pooled. The observed severe imbalance in B is much more sensitive to the tail. At 31 the MALA minus guide difference in the above-threshold portion of B alone is +7.25 µHa/e. Its direct second moment need not exist. The missing **unobserved** tail and any broader path bias cannot be bounded by these diagnostics. Guided-only results and a second independent parent law are important sensitivity tests.
