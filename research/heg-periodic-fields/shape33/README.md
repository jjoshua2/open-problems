# Density triangles beyond the principal Bragg star

**Both polarized trials improved at 128 electrons and $r_s=33$.** The gains relative to [Response](../response33/README.md) are nearly equal. After the update the direct fluid minus crystal gap is +.406 ± .190 µHa/e. The twists disagree and the fresh mean misses three standard errors. Shape is a scalar update at fixed nodes. This is a finite-cell comparison of trial states.

[Plan](plan.md) · [Geometry](geometry.json) · [Training G](shapeG.json) · [Training C](shapeC.json) · [Screen](screen_shape.json) · [Direct](direct.json) · [Commands](replay.md)

## Independent production chains

Raw direct energies in µHa/e, equal sampling budget, recomputed signed chain deletions. The last column is the largest error on the difference from 8 to 2048 cycles per block.

| Final twist | Fluid | Floating crystal | Fluid minus crystal | Max block |
|---|---:|---:|---:|---:|
| 10 | −29221.614 ± .144 | −29221.517 ± .189 | −.097 ± .237 | .235 |
| 11 | −29220.728 ± .209 | −29221.636 ± .210 | +.908 ± .296 | .251 |
| Both | −29221.171 ± .127 | −29221.577 ± .141 | +.406 ± .190 | .174 |

The independent absolute differences against the earlier direct Response runs are +.303 ± .179 in G and +.029 ± .182 in C. Use the paired evidence for the smaller changes below.

| Response minus Shape | Fluid | Crystal |
|---|---:|---:|
| Paired raw local energy | +.1634 ± .0207 | +.1660 ± .0209 |
| Price, new direct paths | +.1371 ± .0078 | +.1495 ± .0091 |
| Largest block error on price | .0091 | .0089 |
| Price at 10 | +.1425 ± .0103 | +.1503 ± .0137 |
| Price at 11 | +.1316 ± .0118 | +.1487 ± .0119 |
| Prior screen | +.1257 ± .0083 | +.1342 ± .0109 |

The raw and gradient-price gains pass the .03 and three-SE gates. On the new paths the reweighted Response gap is .403 ± .190. The paired difference in the two gains is −.0027 ± .0294 raw and −.0124 ± .0120 by price. The previous absolute gap of +.679 ± .171 used a different sample. Attributing the entire change in that estimate to this update would be misleading.

The batch gaps were +.442 and +.369, uniform +.498 ± .291 and ordered +.313 ± .221. Dropping any one chain gives +.337 to +.458. The early minus late gap was +.346 ± .342. The star power remains sharply distinct, .01204 ± .00003 G versus .07661 ± .00011 C. There is no independent spin signature in an all-up calculation.

## Construction and checks

Let $\rho_q=\sum_i e^{iqx_i}$. For each sorted radial bin in [the plan](plan.md), sum $\mathrm{Re}(\rho_a\rho_b\rho_c)/(12N^2)$ over ordered triples with $a+b+c=0$, excluding zero and all six principal Bragg legs. The [integer construction](mesh33.py) gives 348,198 ordered terms, 29,064 representatives, 95 with two equal legs and 294 nonempty bins at 128. At 64 the numbers are 82,242, 6,876, 45 and 263. The labels are shapes. Distinct orientations can share a label. [Tests](geometry_test.py) independently count all multiplicities, compare values and traces, and check symmetries. For the trace subtract coincidences $\sum|\rho|^2-2N$ before using the distinct-particle Laplace eigenvalue $-\sum|q|^2$. The largest independent trace error is below $7\times10^{-13}$, and the largest scalar gradient error is below $5\times10^{-11}$.

For old columns $B$ and new columns $T$, use $T-BM_{BB}^{-1}M_{BT}$ in row-vector notation. $M$ is the positive absolute-weighted gradient Gram on independently selected metric points. The smallest eigenvalues of the normalized old Gram were .073 G and .032 C. Residual minima were .0143 and .0148. Projection leaves 97.0% and 96.3% of median squared norm by column, with normalized cross entries below $2\times10^{-16}$. Both the force and physical kinetic metric use signed averages. The nonlinear cap and a change of measure break exact orthogonality. The two-force model predicted gains .136 and .158. No training prediction counts as a measured energy.

Write $F$ for the Response log step, $H$ for the new separately capped log step, $K=10^6/(2Nr_s^2)$, and $E_0$ for Shared local energy. On the older long banks compare the signed estimates
$$
E(J)=\frac{\sum a e^{2J}(E_0+K|\nabla J|^2)}{\sum a e^{2J}},
\quad J=F,\ F+H.
$$
The cross price $2K\nabla F\cdot\nabla H$ averages −.000534 G and +.002025 C under the new weights. The screen reuses earlier validation banks and retains at least 98.66% of the Response weight ESS fraction. Fresh paths use full Shape acceptance and independent endpoint energies for both wavefunctions, with the original bare guide.

## Warnings and failed checks

* C11 balance $B=T_{\rm Laplacian}-T_{\rm gradient}$ was +16.19 ± 4.61 in batch 1 and −1.61 ± 6.75 in batch 2. Its time difference is −4.59 ± 7.06 combined. The C11 price gain's start difference −.0683 ± .0164 changed to +.0274 ± .0385. **Both C11 jobs have a larger early gain**, combined +.0562 ± .0137, with a .0242 block error. Raw gain time difference +.1027 ± .0443. The full C11 energy shift was −.012 ± .322. This time dependence of the paired diagnostic deserves an independent repeat.
* Both-twist B is +1.30 ± 3.08 G and +7.55 ± 2.87 C. C10 batch 1 flagged weak0 and raw gain by time. Those flags did not repeat. G10 batch 2 flagged energy by start +.775 ± .258. Keep both starts.
* The second G10 job [stopped](stop.txt) at the absolute tolerance on the reconstruction of $B$. [Same-seed replay](batch2/reconstruction.json) reproduced the failure on chain 0 row 3045. The terms total $9.10\times10^{10}$ in absolute magnitude. The difference .00001526 exceeds .00001, is within float64 roundoff at this scale and contributes $1.77\times10^{-17}$ to the signed mean. The audit now also requires the weighted error below $10^{-8}$. All rows remain in the estimate. Only the replay is counted, and the four controls and original C11 card were preserved byte for byte.
* Signed finite differences at all 27 distinct maximum-influence locations in [1](tails1.json) and [2](tails2.json) missed the .03 tolerance at every width on that G10 row, and at two widths on G11 chain 5 row 7002. [Rotated and Cartesian divergence](divergence.json) missed .001 with fine-grid maxima .01111 and .00940. Largest weighted stencil discrepancies across the original widths are $2.74\times10^{-10}$ and $8.48\times10^{-10}$ µHa/e. No cause for the bulk kinetic shift is established by these rows.

Eight chains per phase and twist in each of two batches, 8192 burn and 8192 retained guided HMC plus plain cycles each. Equal batch weights. G signed weight ESS fraction .989–.991, sign 1, max relative weight 1.36. C .636–.660, sign .992–.995, max 31. Energy influence variance 1193–1229 G and 1244–1298 C, draws per effective observation 3.69–3.84 and 2.45–2.60, effective observations per native measurement second 11.2–11.4 and 14.2–15.1 excluding build, restart and smoke overhead. The [cards](batch2/) include all deviations, guide and timing data.

The next useful tests are another C11 time split with changed propagation and a size transfer of radial coefficients to 64 with the projection recomputed in the target cell. Check the discrete bins at both cutoffs. No record or thermodynamic claim.
