# Sharing the angular field lowers both trial energies, leaving a near tie

Three independent batches of 128 polarized electrons on the triangular torus at $r_s=33$, same frozen shared amplitude on the phase-specific parent, equal weights for final twists 10 and 11. All energies in µHa per electron. [Plan](plan.md) · [Attempt ledger](measurements.md) · [Full contrasts](kinetics.md) · [JSON](three.json) · [Replay](replay.md).

| Trial | Fluid | Crystal | Fluid minus crystal |
|---|---:|---:|---:|
| Historical [Local](../dilation33/README.md) | −29220.862 ± .121 | −29221.104 ± .112 | +.242 ± .164 |
| Historical [Shared, shorter crystal](../dilation33/shortC.md) | −29221.299 ± .251 | −29220.539 ± .499 | −.760 ± .559 |
| Fresh Shared 10 | −29221.194 ± .222 | −29220.961 ± .199 | −.234 ± .298 |
| Fresh Shared 11 | −29220.833 ± .289 | −29221.117 ± .186 | +.284 ± .344 |
| **Fresh Shared both** | **−29221.014 ± .182** | **−29221.039 ± .136** | **+.025 ± .228** |

The fresh gaps were −.230, −.062 and +.367. Their between-batch SE is .178, compared with .228 from the independent chain errors and a maximum block SE of .217. Dropping one chain moves the result through zero, from −.043 to +.069. The states have distinct first-star power, .012154 ± .000042 for fluid and .079826 ± .000159 for crystal. This comparison establishes neither a preferred trial at this size nor a thermodynamic phase. There is no spin competition here.

## A small reproducible improvement

The [transfer rule](../dilation33/share.md) uses the midpoint of the 64 and 128 coefficients within each phase, before applying the tanh cap and scaling the offsets per electron. The zeros are unchanged. Use the same signed path to measure the local-fit parent L and the shared state S. With $D=\log|S/L|$ and $K=10^6/(2Nr_s^2)$, compute the L energy by tilting the weights by $\exp(-2D)$. Subtract either the sampled S local energy or $E_L + K|\nabla_X D|^2$ averaged with the original S weights. Integration by parts gives equal expectations. Derivatives are in $X=x/r_s$. Keep both residual and squared-gradient terms. The precision of the second difference applies to the **paired gain**.

| Saving L minus S | Fluid | Crystal |
|---|---:|---:|
| Independent historical L minus fresh S | +.152 ± .219 | −.065 ± .176 |
| Raw paired | +.0371 ± .0164 | +.0062 ± .0204 |
| Paired by gradient price | **+.02171 ± .00328** | **+.01931 ± .00334** |
| Largest block SE of price | .0037 | .0038 |
| Price under any single chain deletion | [.02042, .02244] | [.01827, .02055] |
| Price under any whole batch deletion | [.01876, .02450] | [.01772, .02083] |

Both price gains pass .01 and three chain and maximum block errors. Both raw estimates are compatible with them. The paired difference of estimators is −.0154 ± .0158 in G and +.0131 ± .0200 in C for the price gain minus raw gain. The incremental difference between phases is +.0024 ± .0047. The two gains largely cancel in the gap. The fluid gain depends on twist in this sample (.03184 versus .01158), with the difference falling below three maximum block errors. Separate same-size replication of the fit from cross-size transfer to test how much comes from reduced training noise.

## The old kinetic drift did not recur at its previous size

For crystal twist 11, the short run showed almost opposite shifts in the endpoint kinetic T and the gradient kinetic H. The signed balance B = T − H has zero expectation for a stationary exact integral. Short chains, noisy kinetic terms and cancellations make a flat E trace insufficient.

| Early minus late unless stated | Old short | Fresh matched | Fresh 512 block SE |
|---|---:|---:|---:|
| T | −27.33 ± 5.91 | +5.17 ± 3.72 | 4.07 |
| V | +26.68 ± 5.81 | −5.98 ± 3.70 | 4.09 |
| H | +24.77 ± 9.58 | −4.29 ± 4.25 | 4.54 |
| B | −52.10 ± 14.73 | +9.46 ± 7.86 | 8.47 |
| Bragg, uniform minus ordered | −.002955 ± .000587 | +.000189 ± .000417 | .000549 |

All four original warning magnitudes lie outside three fresh chain and 512-block errors. Comparing both uncertain estimates, B changed by +61.57 ± 16.69 and the Bragg contrast by +.003145 ± .000720. The mean C11 balance is +1.71 ± 3.96. The fresh B shifts were +25.60, −8.77, +11.55 by batch, +.92 ± 10.94 for uniform and +17.90 ± 12.03 for ordered starts. None of twelve equal-length 1024-cycle slices reproduced the original B magnitude. They share chains and supply a descriptive check only.

For each half of the short and three long C11 jobs we rechecked the highest absolute B influence. At both endpoints of each point, signed five-point stencils of both actual states reproduced T, H, B and gradient price to within .00046 at spacing .001. The worst relative gradient discrepancy scaled by one plus absolute component was below 1.3e−8. Substituting sampled-anchor for conditional guide factors changed the short B time contrast by .013 ± .009. Across fresh runs the largest absolute change was .63. No sign or derivative defect was detected. These checks exclude the original large effect on the matched sample. They do not identify a unique cause of the short-run excursion.

**Remaining warnings.** The C11 total-energy time contrast for uniform starts is −1.51 ± .47, with 512-block SE .57 and all three means negative. Ordered starts give −.09 ± .61. The combined contrast is −.80 ± .39. Batch 1 G10 has two start flags for related weak identities, C11 a time flag for the gradient cost term. Batch 3 G10 gives B +20.20 ± 4.77 and G11 a time contrast −18.12 ± 5.92. The overall G and C balances are +3.08 ± 2.61 and +.10 ± 3.26. All production observations remain included. Follow up with independent longer chains at both starts and changed dynamics. Inspect energy within each start in addition to kinetic balance. Avoid treating one short-run standard error as exact.

## Cost and controls

96 production chains, 393216 observations, each ratio using 32768 per job and 28672 after deleting one chain. Subgroups have 4 chains per start, retaining 12288 observations after one deletion. Time halves use all chains, 2048 steps per half. Each window comparison at 1024 steps uses 8192 observations. Primary common blocks use 8 through 2048, the auxiliary split analysis uses 512. All fits predate these trajectories. Each check job used 256 draws after 128 burn and was excluded.

The three runs took 131 min 56 s, about 7.15 CPU core hours, peak process RSS 267680 KiB. Additional endpoint and anchor tests took 228 s and about .22 core hours. Four cores at nice 19. No GPU. Native physics research only. No change to any QMBL entry.
