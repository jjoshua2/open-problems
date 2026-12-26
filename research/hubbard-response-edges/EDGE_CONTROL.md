# Reusing both ends of a sampled hop

**Exploratory follow-up to the [joint screens](JOINT.md).** The original results stay primary. Averaging the two possible orientations of a sampled hop helped a little on 6×16. A separate fitted control was inconsistent on 6×32. None of these estimator changes alters a wavefunction or supplies a new independent measurement.

## Conditioning on an unordered pair

Use the [orbit mixture](JOINT_REPLAY.md) of unnormalized density $D(x)=\sum_j v_j(x)^2$ and choose one of the $d_x$ allowed hops uniformly. For the unordered pair of configurations x and y, the chance that x was the start is

$$
p=\frac{D(x)/d_x}{D(x)/d_x+D(y)/d_y}.
$$

For a selected sample replace any node contribution $G(x)$ by $pG(x)+(1-p)G(y)$, including the parent numerator and normalization. Leave other rows unchanged. With signed translates this requires the full cyclic sum, so the integrand and the hop rule are invariant under moving the origin. This conditional expectation preserves each linear expectation. A sampled ratio can still be biased, and reducing individual-draw variance need not improve a correlated chain estimate.

## A zero-mean subtraction

Let $A_j$ denote one partial amplitude sum, $e_j$ its local energy **per site**, $V$ the interaction energy per site and $H_{xy}$ the hopping matrix element in total units. Then

$$
\sum_y \frac{-H_{xy} A_j(x)A_j(y)}{L D(x)}
=\frac{A_j(x)^2}{D(x)}[V(x)-e_j(x)].
$$

By exchange of x and y, inserting $\lambda_j(x)+\lambda_j(y)$ in the balanced edge estimator has the same expectation as inserting $\lambda_j(x)$ in the node term on the right. Here the edge estimator already includes the half from the symmetric energy identity. The code retains the sampling stride. The difference gives a mean-zero control for each fixed function. We tested $1,g,g^2,g^4$ with $g=\tanh[L(e_j-E_{\rm ref})/\tau]$. The direct cross-term variant subtracts the control for $g^2$. The fitted variant uses ridge regression on 735 and 791, then keeps coefficients fixed for 933. The design itself is retrospective.

| Seed 933 gain, millionths of t per site | Original | Degree weighting | Both ends | Cross term | Fitted |
|---|---:|---:|---:|---:|---:|
| 6×16 eight, .12 | 689(146) | 698(143) | 676(139) | 747(244) | 720(138) |
| 6×16 even four, .12 | 614(133) | 619(133) | 597(131) | 674(229) | 638(124) |
| 6×32 two, .06 | 531(68) | 529(68) | 528(68) | 619(104) | 547(71) |
| 6×32 eight, .06 | 788(125) | 786(125) | 770(123) | 838(145) | 785(124) |

All rows use $\tau=1.5$. Positive values mean lower energy than the current PR on the same chains. Parentheses are delete-a-chain standard errors. The larger cross-term estimates came with larger errors in every row. The first software comparison combined two- and four-column arrays and stopped before producing estimates. The final comparison consistently uses numerator and normalization only.

[All contrasts](edge_control.csv) · [Chain analysis](edge_control.py) · [Run log](edge-control.log). On [45 exact ring enumerations](exact_control.csv), absolute ratio errors were below $8\times10^{-15}$ and the largest absolute control expectation was below $1.4\times10^{-17}$. Accumulating the separate unnormalized node sums in floating point gave a maximum discrepancy of $2.75\times10^{-12}$. See the [exact replay](exact_control.py) and [log](exact-control.log). Run both scripts from this folder with the saved joint arrays and the sibling small-cell code.

## Host timing

[Separate synthetic workload](cost_probe.py) · [Log](probe.log). With five OpenMP threads, one BLAS thread and passive OpenMP waiting, the two-term host handled 384 batches of 64 proposals in 10.71 seconds wall time, 25.76 CPU seconds. After warm-up both translates recorded zero full rebuilds, 4,587 cached advances and 19,989 nearby evaluations each. The workload mixes a uniformly chosen allowed hop with 25% site exchanges and includes Python proposal generation. It omits the scorer's interprocess communication, compilation, random initialization and local-energy calculations. It cannot predict a passing verifier run. Use the [host build instructions](GROUPED.md) and run the script with argument `grouped-two`.

The first sampler requests 49,152 proposal batches just for burn-in and 393,216 more after that for 131,072 samples. At the short probe's rate those batches alone would take about 3.43 hours. The scorer must also evaluate all connected configurations and run its checks under a four-hour cap. The full pair has a separate run plan. No speed measurement or energy screen replaces that pair.
