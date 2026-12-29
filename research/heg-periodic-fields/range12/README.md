# Two ranges and a matched control in the polarized 2D electron gas

**The shorter range matters.** With the same 597 coefficients available at either length, shortening the second field from 1 to .72 of a triangular spacing lowers the fluid energy by .767 ± .010 at 64 and .759 ± .010 at 128. It lowers the crystal by .465 ± .010 and .482 ± .010. All numbers are µHa per electron. These are paired gains on fresh trajectories. [The controlled comparison](matched.md) keeps the parent, training data, optimizer and amplitude cap fixed. The earlier single-step rescaling missed much of the benefit.

**The 128 fluid advantage survives.** The best directly measured 128 fluid here gives **−30067.053 ± .220** against **−30065.637 ± .268** for its matched crystal. At 64 the gap remains unresolved. These are our own samples on custom triangular tori with final twists 10 and 11, fully polarized, $r_s=32$. The results concern these finite trial families only. The crystal uses a signed translation integral.

[Plan](plan.md) · [Direct checks](direct.md) · [Matched fits](matched.md) · [Order and Mixed confirmation](mixed.md) · [Derivations](estimates.md) · [Commands and resources](replay.md)

## Ordinary local energies on independent paths

| N | Trial | Fluid | Crystal | Fluid minus crystal | Largest block SE on gap |
|---:|---|---:|---:|---:|---:|
|64|[Short](data/direct01.json)|−30077.807 ± .148|−30078.322 ± .148|+.515 ± .209|.206|
|64|[Mixed](data/mixed64pool01.json)|−30078.376 ± .171|−30078.998 ± .173|+.622 ± .243|.266|
|64|[Selected](data/target64pool.json)|−30078.831 ± .246|−30078.510 ± .265|−.321 ± .362|.388|
|128|[Short](data/direct01.json)|−30066.049 ± .112|−30064.882 ± .117|−1.167 ± .161|.160|
|128|[Mixed](data/mixed128pool01.json)|−30066.770 ± .135|−30065.437 ± .134|−1.333 ± .190|.201|
|128|[Selected](data/target128pool.json)|−30067.053 ± .220|−30065.637 ± .268|−1.416 ± .346|.322|

The errors are one chain SE conditional on each fixed trial. Compare the absolute rows with independent errors. For small changes use the paired tests below. Short is the previous Inner trial, directly sampled twice by both ordinary and gradient-guided HMC. Mixed couples two angular environments at each center. It has two new guided repetitions. Selected uses the same 2,060-term space and another range and damping choice, with one new guided set. In total these three comparisons use 2,752,512 retained configurations. All fitted multipliers are positive scalars. Each family retains its own original nodes.

## Choice of the second cutoff

The original .08 log SD limit was binding for the fluid. On 128/31 [train eight variants per phase](window.md) with a common .16 limit and .65 cap. The table gives paired savings relative to Mixed on 31 panels 3–5, **used for selection**. The first range stays at 1. Radial support ends at twice each length.

| Second length | G, .03 damping | G, .003 | C, .03 | C, .003 |
|---:|---:|---:|---:|---:|
|.54|+.264|+.392|+.041|+.046|
|.63|+.279|**+.448**|+.061|**+.137**|
|.72|+.194|+.395|+.003|+.100|
|.84|−.180|+.142|−.225|−.046|

[Both winners](data/windows31.json) have a cutoff of 1.26 spacings. The ideal second shell is at $\sqrt3$. A field cutting just outside the first shell (.54) loses flexibility, while the longest tested one (.84) loses energy in several comparisons. The optimum belongs to this basis, solver and parent. It need not be a physical correlation length. [Fluid coefficients](data/windowFitG63.json) and [crystal coefficients](data/windowFitC63.json) use the **low** key. Coefficients and $r_s$-scaled lengths transfer unchanged, with log offsets proportional to N.

## Frozen transfer to 32 and fresh confirmation

The first two numerical columns use the independent Mixed paths. The next two use new paths with the selected state in the acceptance law. Both paired price columns estimate the saving using the Wide local energy and the two actual gradient prices. The last column uses the selected ordinary local energy instead. The change of measure includes the exact signed projection and guide correction. Every error uses common chain deletions within its own path set.

| N | Phase | Predicted level | Paired price gain on Mixed | Paired price gain on Selected | Gain with local Selected |
|---:|---|---:|---:|---:|---:|
|64|G|−30078.900 ± .199|.470 ± .017|.492 ± .024|.559 ± .204|
|64|C|−30079.164 ± .188|.102 ± .008|.099 ± .015|.025 ± .180|
|128|G|−30067.246 ± .150|.466 ± .017|.458 ± .030|.514 ± .161|
|128|C|−30065.647 ± .136|.131 ± .009|.152 ± .012|.294 ± .142|

Both paired price tests favor Selected at both sizes. The largest block SE on the fresh paired gains is .030. The local comparison alone is too noisy for a conclusion in either crystal or the 64 fluid. The apparent deterioration of the 64 C absolute mean versus Mixed is preserved. The predicted gaps at [64](data/windows32_64_01.json) and [128](data/windows32_128_01.json) are +.264 ± .274 and −1.599 ± .202. The fresh gaps differ by −.585 ± .453 and +.183 ± .401, respectively. Keep the 64 sign reversal unresolved. Fresh gaps by final twist are −.373 ± .463 and −.268 ± .555 at 64, −1.756 ± .447 and −1.076 ± .529 at 128.

[Selection and chain audit](data/verified.json) · [Direct-versus-predicted audit](data/verifiedTarget.json) · [Fresh evaluator](target.py) · [Independent reduction](targetcheck.py)

## Reliability and interpretation

* **Selected, 64.** The guided twist-10 fluid has an even-minus-odd start difference of +1.588 ± .332, and start warnings for both reweighted parents and the integrated form. Retain that result. The two pooled kinetic residuals are +.71 ± 4.78 and +1.45 ± 4.23. Minimum signed weight ESS fraction .564, minimum sign .961, maximum relative weight 33.60. Integrated times 1.87–2.83, energy influence variance 2715–3607, throughput 47–60 effective draws/s. The four jobs took 1,597 s, peak 221,072 KiB.
* **Selected, 128.** No individual three-error flags in the fresh set. Kinetic residuals −.36 ± 4.45 and −6.32 ± 3.26. Minimum ESS fraction .645, minimum sign .994, maximum relative weight 37.18. Integrated times 2.64–3.45, energy influence variance 1343–1458, throughput 16–18 effective draws/s. Time 3,820 s, peak 336,984 KiB. Preserve the [earlier guided start warning](direct.md). No independent reimplementation of the sampler has been used.
* The [order test](mixed.md) shows approximately inverse-size Bragg power in the fluid and a persistent peak in the crystal. From Short to Mixed the alignment change beyond both cutoffs is below two chain errors in all four tests, while the energy gains are resolved. The energy ranking is sensitive to the cell and to the allowed correlations. A useful next test on these cells is direct transfer of Selected to $r_s=33$, both twists and both sizes, with ordinary and guided checks. Freeze the predicted change in $r_s^2(E_G-E_C)$ using the potential contrast at 32 before scoring. Then check the separate error from relaxing the Refit parent. Include a third size and other spin sectors before inferring a phase.

### Frozen dilation to the next density

With wave functions fixed in scaled coordinates, $E(s)=(32/s)^2T(32)+(32/s)V(32)$ exactly. Thus $s^2(E_G-E_C)$ is linear, with slope $32(V_G-V_C)$. Because $E=T+V$ holds in each deletion, $2\operatorname{cov}(T,V)=\sigma_E^2-\sigma_T^2-\sigma_V^2$. The [forecast](data/forecast.json) and [calculation](predict.py) propagate this covariance. The Selected gap at 33 is **+1.530 ± .358** at 64 and **+.409 ± .319** at 128 if the whole state is dilated. The corresponding zeros of the frozen curves are 32.165 ± .186 and 32.765 ± .183 by linear error propagation. Mixed gives 31.697 ± .119 and 32.676 ± .101. These curves reuse the 32 draws exactly. Changing the cusp, relaxing nodes, or refitting at 33 changes the equation. Treat the numbers as forecasts for how small the relaxation difference might be, with no statistical allowance for that modeling error.

### Targeted repeat of the 64 G twist-10 start check

The original guide job had a +1.588 ± .332 start contrast in energy. Keep it in the main estimate. The [follow-up](longstart.py) used the same 12-chain design with .44 and .235 start widths, 8,192 discarded steps instead of 4,096, and 4,096 retained steps. With independent seeds 85000000 and 85000001 the two start differences were +.539 ± .654 (direct) and −.428 ± .680 (guided). Their [equal mean](data/longstart.json) is +.055 ± .472 and the new energy is −30078.730 ± .231. Neither follow-up had a three-error flag. This fails to reproduce the start effect. Changing both seeds and warm-up cannot isolate the cause. The two jobs took 962 s in total and peak RSS was 217,708 KiB.
