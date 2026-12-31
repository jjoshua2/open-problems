# One correction per phase saves energy at both sizes

**Keep the half-sum.** Transferring the 2060 coefficients unchanged from the other size improves Carry in every case, but generally loses to fitting locally. The same arithmetic mean of the 64 and 128 vectors beats the local fit at both sizes, on both held-out source laws. Use a separate mean for each phase. These are paired variational estimates on previously sampled configurations. No new independent absolute energy was measured here.

The [plan](share-plan.md) and [code](share33.py) were [fixed before the replay](https://github.com/jjoshua2/open-problems/commit/ce4c4d04864f63f9da2b91b509b40709294f3b5b). The original Local results were already known. For target N, take the original N-dependent Carry parent. Add a scalar log term with slopes $(b_{64}+b_{128})/2$, offset $N(c_{64}/64+c_{128}/128)/2$ and the original .45 tanh cap. Average before capping. These are the four files [G64](data/fit64G.json), [G128](data/fit128G.json), [C64](data/fit64C.json) and [C128](data/fit128C.json). Keep all amplitudes and energies in float64. Only Other is a pure cross-size prediction. Shared includes the target fit. The zeros are unchanged.

## Held-out results at radius 33

All entries are µHa/e reductions. G is the polarized fluid, C the signed translated crystal. The first three columns of results are relative to Carry. The last two compare directly against Local. Errors are paired chain jackknife SE with equal final twists. Use [shared.json](data/shared.json) for both twists, absolute reweighted estimates, lag errors, blocks, leave-one shifts and start and time contrasts. Each source comprises 12 × 4096 configurations per twist, disjoint from each other and all training. No pooling between sources.

| Target | Source | Local | Other | Shared | Other over Local | Shared over Local | Max block SE of last |
|---|---|---:|---:|---:|---:|---:|---:|
| 64 G | Carry 2 | .1357 ± .0102 | .0962 ± .0109 | .1569 ± .0091 | −.0396 ± .0106 | .0212 ± .0052 | .0049 |
| 64 G | Local 0 | .1565 ± .0105 | .1095 ± .0086 | .1738 ± .0081 | −.0470 ± .0104 | .0174 ± .0052 | .0050 |
| 64 C | Carry 2 | .1344 ± .0115 | .0926 ± .0094 | .1526 ± .0094 | −.0418 ± .0095 | .0181 ± .0047 | .0053 |
| 64 C | Local 0 | .1240 ± .0093 | .0826 ± .0064 | .1426 ± .0070 | −.0414 ± .0077 | .0186 ± .0039 | .0049 |
| 128 G | Carry 2 | .1620 ± .0120 | .1422 ± .0120 | .1926 ± .0108 | −.0198 ± .0104 | .0306 ± .0052 | .0052 |
| 128 G | Local 0 | .1682 ± .0104 | .1463 ± .0116 | .1977 ± .0099 | −.0218 ± .0098 | .0295 ± .0050 | .0052 |
| 128 C | Carry 2 | .1031 ± .0092 | .0725 ± .0151 | .1263 ± .0106 | −.0306 ± .0133 | .0232 ± .0067 | .0059 |
| 128 C | Local 0 | .0911 ± .0084 | .0600 ± .0079 | .1140 ± .0072 | −.0311 ± .0075 | .0229 ± .0037 | .0050 |

The last gain exceeds .01 and three chain and maximum block SE on each of the eight means. Every individual twist has a positive point estimate, several below three SE. All 192 single-chain deletions of these means leave savings above .0154. At 128 the extra G saving minus C saving is .0074 ± .0084 and .0067 ± .0062 on Carry and Local respectively. At 64 it is .0031 ± .0071 and −.0012 ± .0065. Both phases benefit. This cannot resolve the [original near tie](README.md).

## Why can averaging beat the local fit?

Let L, O and S be energies for local, other and shared. The midpoint excess $J=(L+O)/2-S$ measures the benefit over the mean of the two energies. The benefit over Local is $L-S=J+(L-O)/2$. The loss from importing a worse endpoint cancels part of J. With a purely quadratic gradient cost and fixed weights the savings is proportional to the squared gradient of the difference field. Changes of weights and the tanh make that argument approximate. Evaluate the [actual signed contribution](midpoint-plan.md) using each individual ratio, including the new gradient cross term. This diagnostic was prompted by the first bank. [Before the Local pass](https://github.com/jjoshua2/open-problems/commit/7862ef6acd9b77dc6014931e82051572d8de25d8) I predicted the price would account for over 90% of J there.

| Target | J on Carry | Price on Carry | J on Local | Price on Local |
|---|---:|---:|---:|---:|
| 64 G | .04096 ± .00011 | .04084 | .04085 ± .00013 | .04090 |
| 64 C | .03903 ± .00011 | .03871 | .03927 ± .00011 | .03890 |
| 128 G | .04052 ± .00014 | .04010 | .04047 ± .00010 | .04043 |
| 128 C | .03855 ± .00011 | .03785 | .03842 ± .00011 | .03810 |

The Local fraction ranges from 99.0% to 100.1%. The other contribution can have either sign. [Paired differences and uncertainty](data/midpoint.json) use the same draws with separate denominators. The decomposition depends on the source. J is much more precise than the benefit over Local because it cancels first-order differences. This suggests testing a shared noisy update before adding parameters. It cannot establish whether the advantage comes from less estimation noise or a more transferable physical direction. Compare two same-size independent fits to this cross-size average at equal total training effort on a third untouched bank.

## Diagnostics and replay

The source estimates and Carry 2 Local gain reproduce the original cards. On Local 0 the reverse price check versus the directly reweighted parent differs by −.0665 ± .0622 and −.0028 ± .0781 at 64 G and C, +.0107 ± .0466 and −.0246 ± .0420 at 128. Keep the 128 G price start splits on both twists, the G11 Local gain start split and the C10 Other comparison time splits. No flag for a start or time split of Shared over Local. Conditional on these fits, unobserved tails and optimizer uncertainty remain open.

Across transfers the minimum signed ESS fraction was .532, minimum mean sign .957 and largest absolute normalized weight .001011. Ratio split R-hat ≤1.0017. Estimated autocorrelation lengths were 1.65 to 3.66 draws, ESS/s 15.75 to 68.59 including sampling, influence variances .766 to 6.031 (µHa/e)². Four crystal configurations exceeded 10% of squared influence on at least one tracked comparison, maximum 19.2%. All [four checks](data/sharepoints.json) passed. Three had negative translation products. Replaying the signed endpoint stencils at .001 gave worst absolute residual .000468 µHa/e across the monitored kinetic, energy and balance terms. The added-field gradients agreed with direct value stencils within 6.1e−9. Nothing was dropped.

From research/heg-periodic-fields, with [the original environment](replay.md), run the last two commands to verify the compact records without binaries or coordinate files. In a disposable copy containing the original banks and no share*.json or midpoint.json outputs run all commands, adding --save to the final command. Use the prior sampler configuration and hashes.

```bash
source flex24/env.sh
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=dilation33:range12:$PYTHONPATH
run_heg dilation33/share33.py carry
run_heg dilation33/share33.py local
run_heg dilation33/sharepoints.py
run_heg dilation33/share33.py reduce
run_heg dilation33/midpoint.py
```

December 31 UTC. Launch index bcacb4e2c4209053221acec12901611280f94a70, follow-up point checks at 487e46b46f90f8beb457707562aec8f4a624d0f8. CPU mask 16,18,20,26 nice 19. Carry 474.18 s, Local 399.24 s, reduction .23 s, point checks 37.73 s. Total 911.38 s wall and .71 CPU core hours excluding trivial compact arithmetic. Peak process RSS 275148 KiB. Reused 786432 observations on 192 chains.
