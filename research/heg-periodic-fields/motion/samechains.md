# A baseline and a gain can share chains

For a fixed phase and twist, let $X$ be the full direct Cross estimate and $A$ the direct Flex estimate. Let $g$ be the Cross minus Flex [signed gain](three.md) using thinned positions from both banks. Then $X-g$ and $A$ have the same large-sample target, up to mixing and integration errors. Their difference $R=X-A-g$ checks internal consistency. Their errors can be correlated even when X and A use independent seeds.

The [specified follow-up](three.md) uses $D=(4/5)(X-g)+(1/5)A$. The ratio 4 to 1 is the original ratio of counts 8192 to 2048 per chain. Autocorrelation, signed normalization and fluctuations in g can make other weights better. We did not optimize the weights. This sensitivity analysis was devised after the HMC runs and during the third repeat. It cannot replace an independent measurement.

## How the error is calculated

There are two independent sets of 12 chains. For each deletion on side X, take the signed full-bank ratio after removing that chain. Pair it with the bridge result computed without the **same** chain, after solving the relative normalization again. Keep A fixed. Do the reverse on side A. Denote the vector $(X,A,g)$ after deleting chain $j$ on side $s$ by $v_{sj}$ and the mean of the deletions on this side by $\bar v_s$. Then

$$
V=\sum_{s=X,A}\frac{m_s-1}{m_s}\sum_j(v_{sj}-\bar v_s)(v_{sj}-\bar v_s)^\top,\qquad
\sigma^2_D=c^\top V c,\qquad c=(.8,.2,-.8).
$$

The archived signed sums and gainDeleted tables suffice for this calculation. Independence gives $V_{XA}=0$. Retain $V_{Xg}$ and $V_{Ag}$. Compare with applying the linear contrast before jackknifing. On the synthetic case $g=X-A$, the residual must have zero error and $D$ exactly the variance of A. Reversing the deletion order for A in one term leaves every marginal error unchanged, yet gives a spurious residual error.

Each result has three columns in [the archive](data/samechains.json). They are the point, the delete-chain SE and an envelope for possible block errors. For any contrast $(a,b,c)$ and the three separate largest observed block errors $s_X,s_A,s_g$, the envelope is

$$
\sqrt{a^2s_X^2+b^2s_A^2}+|c|s_g.
$$

This uses independence of the two direct sources and allows the worst covariance with the signed gain. It bounds combinations of those estimated errors on the recorded block grids. Longer autocorrelation or unseen tails may increase the true error further. Independent jobs combine in quadrature. Conventional and bounded crystal shifts reuse the same physical positions. HMC and Langevin use disjoint chains. Never treat the combined row or the [earlier indirect estimates](flex_result.md) as additional independent data.

## Reproduction

From the HEG research root using standard Python 3.10 and assertions, run

~~~bash
nice -n 19 python3 -BS motion/samechains.py --check
~~~

For a freshly generated dataset run without the flag. Creation is exclusive. The HMC-only audit is available with `--hmc-only`. The historical Flex summary, guide and direct chain digests, source registration, fitted parameters and third-repeat program hashes are checked before pooling. The checks operate on saved metadata and sufficient statistics. They cannot independently validate the original sampler or local-energy implementation.

## Results

The following are **fluid minus crystal** at 128/31, in µHa/e. All 12 job pairs are disjoint for sampling and conditional on the same fit. Each line reports the two estimates, their consistency contrast and the count-weighted estimate. The last column applies to the latter. Estimates within a line are correlated. Both X5 and the two earlier HMC pairs are used in the combined analysis.

| Chains | Direct Flex | Cross less gain | Residual | Count-weighted | Block envelope |
|---|---:|---:|---:|---:|---:|
| HMC A0–1 | −.502 ± .284 | −.287 ± .141 | +.216 ± .317 | −.330 ± .126 | .140 |
| Langevin A2 | +.271 ± .522 | −.680 ± .195 | −.951 ± .558 | −.490 ± .188 | .223 |
| Equal repeats | −.244 ± .257 | −.418 ± .114 | −.173 ± .282 | −.383 ± .105 | .120 |
| Equal repeats, bounded | −.336 ± .269 | −.450 ± .119 | −.114 ± .294 | −.427 ± .109 | .124 |

The conventional count-weighted fluid and crystal means are −30956.883 ± .085 and −30956.500 ± .062. The conventional count-weighted differences at twists 10 and 11 are −.459 ± .152 and −.307 ± .145. Neither sampler's count-weighted result by itself exceeds three times its envelope. The conventional A2 residual is about 1.7 chain errors. More direct sampling on independent dynamics is warranted. This analysis can improve precision by using the longer Cross chains, but cannot diagnose biases common to the estimators.

A separate arithmetic check recomputed the 24 job and projection combinations using pairwise differences between deleted-chain contrasts. The identity $\sum_{i<j}(z_i-z_j)^2=m\sum_i(z_i-\bar z)^2$ avoids forming the covariance matrix. The largest difference from the reported values and errors was $1.1\times 10^{-11}$ µHa/e. To allow for reduction order, the portable replay accepts absolute differences below $5\times10^{-10}$ for floats, with exact types, keys and discrete values.
