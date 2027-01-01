# Change of propagation and run length

E, B and price gains are µHa/e. G labels the fluid and C the crystal. E is the ordinary signed local energy. [Results](long.json) · [Trial specification](plan.md). Tests are excluded throughout.

## Interrupted jobs

| Attempt | Motion / shift | Burn | Requested / propagated | Result |
|---|---|---|---|---|
| [Original 1 C11 test](failed-control.json) | 95680111 / 95980111 | 128 | 256 / 256 | No estimate. Three failed uniform denominators. [Trace](failure.txt) |
| [Reproduction](diagnose.py) | Same | 128 | 256 / 256 | Same failure, signs match. No estimate |
| [Interrupted 1 G11](interruption.txt) | 94680101 | 8192 | 65536 / 65536 | Diagnostic sign error before archive. No estimate. Same seed replay below |

The first four extended tests and first C11 are listed once. [Initial files](first.sha256) · [restored bank and cards](preserved.sha256). All files in the hashes match.

| Job | Seed | Shift | Burn | Requested / retained | E | Price gain | Warnings | s |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| [1 C11 check](batch1/directC11test.json) | 95680111 | 95980111 | 2048 | 2048/2048 | excluded | — | E splitRhat, Bragg splitRhat | 329.2 |
| [1 G11 check](batch1/fresh128G11test.json) | 95680101 | — | 128 | 256/256 | excluded | — | T lagLimit, V lagLimit, B lagLimit, weak1 lagLimit, gainPrice influence, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 28.0 |
| [1 C10 check](batch1/directC10test.json) | 95680110 | 95980110 | 2048 | 2048/2048 | excluded | — | E splitRhat, Bragg splitRhat | 316.7 |
| [1 G10 check](batch1/fresh128G10test.json) | 95680100 | — | 128 | 256/256 | excluded | — | price lagLimit, gainPrice lagLimit, B influence, gainPrice influence, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 25.6 |
| [1 C11](batch1/directC11.json) | 94680111 | 94980111 | 8192 | 65536/65536 | −29221.399 ± 0.258 | 0.0219 ± 0.0071 | weak1 start | 1553.7 |
| [1 G11](batch1/fresh128G11.json) | 94680101 | — | 8192 | 65536/65536 | −29221.194 ± 0.248 | 0.0302 ± 0.0044 | E start, priceForm time, priceForm start, baseline time, baseline start | 1395.2 |
| [1 C10](batch1/directC10.json) | 94680110 | 94980110 | 8192 | 65536/65536 | −29220.931 ± 0.181 | 0.0121 ± 0.0029 | none | 1701.0 |
| [1 G10](batch1/fresh128G10.json) | 94680100 | — | 8192 | 65536/65536 | −29221.053 ± 0.182 | 0.0294 ± 0.0059 | none | 1455.9 |
| [2 C11 check](batch2/directC11test.json) | 95680211 | 95980211 | 2048 | 2048/2048 | excluded | — | Bragg splitRhat | 311.1 |
| [2 G11 check](batch2/fresh128G11test.json) | 95680201 | — | 128 | 256/256 | excluded | — | T lagLimit, V lagLimit, B lagLimit, price lagLimit, gainPrice lagLimit, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 27.6 |
| [2 C10 check](batch2/directC10test.json) | 95680210 | 95980210 | 2048 | 2048/2048 | excluded | — | ratio splitRhat, Bragg splitRhat | 317.0 |
| [2 G10 check](batch2/fresh128G10test.json) | 95680200 | — | 128 | 256/256 | excluded | — | price lagLimit, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 22.4 |
| [2 C11](batch2/directC11.json) | 94680211 | 94980211 | 8192 | 65536/65536 | −29221.180 ± 0.237 | 0.0306 ± 0.0070 | none | 1723.1 |
| [2 G11](batch2/fresh128G11.json) | 94680201 | — | 8192 | 65536/65536 | −29220.525 ± 0.277 | 0.0339 ± 0.0069 | none + stencil | 1429.3 |
| [2 C10](batch2/directC10.json) | 94680210 | 94980210 | 8192 | 65536/65536 | −29221.234 ± 0.168 | 0.0125 ± 0.0067 | none | 1703.3 |
| [2 G10](batch2/fresh128G10.json) | 94680200 | — | 8192 | 65536/65536 | −29221.021 ± 0.229 | 0.0212 ± 0.0086 | none | 1448.3 |

## Efficiency and sign

Variance uses energy influence. Time is integrated autocorrelation in cycles. ESS/s includes controls within each production card. Fraction refers to signed weight ESS before temporal dependence. Share is the largest fraction of squared influence among all twelve diagnostics. R-hat uses split signed influences.

| Job | Variance | Time | ESS/s | Fraction | Sign | Max weight | Share | R-hat | Hold | HMC/plain |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| [1 C11](batch1/directC11.json) | 1340.5 | 2.59 | 16.3 | 0.6608 | 0.99669 | 0.000415 | 0.0689 | 1.00076 | 15 | 0.483/0.247 |
| [1 G11](batch1/fresh128G11.json) | 1218.0 | 3.92 | 12.0 | 0.9892 | 1.0 | 2e-05 | 0.0098 | 1.00141 | 19 | 0.469/0.256 |
| [1 C10](batch1/directC10.json) | 1249.9 | 2.62 | 14.7 | 0.6583 | 0.99671 | 0.000507 | 0.0439 | 1.00111 | 18 | 0.482/0.244 |
| [1 G10](batch1/fresh128G10.json) | 1234.4 | 3.61 | 12.5 | 0.9892 | 1.0 | 2e-05 | 0.0059 | 1.00129 | 15 | 0.472/0.252 |
| [2 C11](batch2/directC11.json) | 1263.8 | 2.71 | 14.0 | 0.6475 | 0.99136 | 0.000361 | 0.0233 | 1.00089 | 15 | 0.483/0.244 |
| [2 G11](batch2/fresh128G11.json) | 1201.9 | 3.71 | 12.4 | 0.9895 | 1.0 | 2.1e-05 | 0.0047 | 1.00073 | 15 | 0.472/0.258 |
| [2 C10](batch2/directC10.json) | 1251.1 | 2.59 | 14.8 | 0.6605 | 0.99493 | 0.000331 | 0.0224 | 1.00118 | 14 | 0.488/0.245 |
| [2 G10](batch2/fresh128G10.json) | 1202.1 | 3.85 | 11.8 | 0.9894 | 1.0 | 2e-05 | 0.0137 | 1.00117 | 21 | 0.470/0.253 |

| Job | E start | Start 512 SE | E time | Uniform time | Ordered time | B | B time | Raw gain |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| [1 C11](batch1/directC11.json) | −0.063 ± 0.557 | 0.463 | 0.439 ± 0.679 | −0.573 ± 1.020 | 1.443 ± 0.662 | −8.82 ± 6.01 | −10.03 ± 10.85 | −0.0024 ± 0.0437 |
| [1 G11](batch1/fresh128G11.json) | 1.211 ± 0.205 | 0.546 | −1.193 ± 0.414 | −0.974 ± 0.505 | −1.413 ± 0.717 | −0.97 ± 4.82 | −2.25 ± 14.69 | 0.0243 ± 0.0178 |
| [1 C10](batch1/directC10.json) | −0.463 ± 0.342 | 0.478 | −0.011 ± 0.714 | −0.619 ± 1.118 | 0.589 ± 0.948 | 1.79 ± 7.34 | −1.47 ± 12.01 | −0.0155 ± 0.0447 |
| [1 G10](batch1/fresh128G10.json) | 0.248 ± 0.381 | 0.499 | −0.454 ± 0.613 | 0.196 ± 0.898 | −1.104 ± 0.811 | −6.12 ± 7.65 | 1.78 ± 10.61 | 0.0844 ± 0.0383 |
| [2 C11](batch2/directC11.json) | −0.385 ± 0.488 | 0.464 | 0.496 ± 0.359 | 0.399 ± 0.378 | 0.595 ± 0.671 | −2.17 ± 6.95 | −5.06 ± 12.37 | 0.0311 ± 0.0298 |
| [2 G11](batch2/fresh128G11.json) | −0.328 ± 0.584 | 0.484 | 0.109 ± 0.604 | 0.772 ± 0.371 | −0.553 ± 1.126 | −0.02 ± 6.73 | 7.20 ± 8.54 | 0.0272 ± 0.0256 |
| [2 C10](batch2/directC10.json) | −0.368 ± 0.330 | 0.423 | −0.326 ± 0.489 | −0.844 ± 0.846 | 0.196 ± 0.476 | 5.84 ± 6.10 | 8.04 ± 16.50 | −0.0070 ± 0.0283 |
| [2 G10](batch2/fresh128G10.json) | 0.824 ± 0.364 | 0.504 | 0.213 ± 0.422 | 0.139 ± 0.303 | 0.285 ± 0.859 | 1.14 ± 6.57 | −4.21 ± 13.31 | 0.0476 ± 0.0185 |

## Minimum instantaneous Bragg power over uniform crystal chains

Checkpoints count from the end of the 96 initialization moves. These are instantaneous powers. No frame was discarded based on order.

| Job | 0 | 1 | 4 | 16 | 64 | 256 | 512 | 4096 | 8192 | 12288 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| [1 C11](batch1/directC11.json) | 0.0030 | 0.0051 | 0.0051 | 0.0048 | 0.0055 | 0.0497 | 0.0414 | 0.0749 | 0.0462 | 0.0542 |
| [1 C10](batch1/directC10.json) | 0.0035 | 0.0032 | 0.0031 | 0.0029 | 0.0096 | 0.0548 | 0.0489 | 0.0358 | 0.0345 | 0.0677 |
| [2 C11](batch2/directC11.json) | 0.0043 | 0.0039 | 0.0038 | 0.0043 | 0.0032 | 0.0558 | 0.0330 | 0.0518 | 0.0449 | 0.0588 |
| [2 C10](batch2/directC10.json) | 0.0033 | 0.0033 | 0.0104 | 0.0056 | 0.0061 | 0.0430 | 0.0564 | 0.0635 | 0.0614 | 0.0387 |

## Equal weights for the longer runs

Gap means fluid minus crystal. Diff means 11 minus 10. Block errors are the maximum across all common widths. Start is uniform minus ordered, time is early minus late.

| Trial | E | Block | Start | Time | B | Raw gain | Price gain | Block |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| G10 | −29221.037 ± 0.147 | 0.185 | 0.536 ± 0.263 | −0.120 ± 0.372 | −2.49 ± 5.04 | 0.0660 ± 0.0213 | 0.0253 ± 0.0052 | 0.0047 |
| G11 | −29220.859 ± 0.186 | 0.196 | 0.442 ± 0.310 | −0.542 ± 0.366 | −0.49 ± 4.14 | 0.0258 ± 0.0156 | 0.0321 ± 0.0041 | 0.0048 |
| C10 | −29221.083 ± 0.124 | 0.161 | −0.416 ± 0.238 | −0.169 ± 0.433 | 3.82 ± 4.77 | −0.0112 ± 0.0265 | 0.0123 ± 0.0037 | 0.0043 |
| C11 | −29221.289 ± 0.175 | 0.171 | −0.224 ± 0.370 | 0.467 ± 0.384 | −5.50 ± 4.60 | 0.0144 ± 0.0264 | 0.0263 ± 0.0050 | 0.0044 |
| Gboth | −29220.948 ± 0.118 | 0.133 | 0.489 ± 0.203 | −0.331 ± 0.261 | −1.49 ± 3.26 | 0.0459 ± 0.0132 | 0.0287 ± 0.0033 | 0.0032 |
| Cboth | −29221.186 ± 0.107 | 0.116 | −0.320 ± 0.220 | 0.149 ± 0.289 | −0.84 ± 3.31 | 0.0016 ± 0.0187 | 0.0193 ± 0.0031 | 0.0031 |
| gap10 | 0.045 ± 0.192 | 0.241 | 0.952 ± 0.355 | 0.048 ± 0.571 | −6.31 ± 6.94 | 0.0772 ± 0.0340 | 0.0130 ± 0.0064 | 0.0064 |
| gap11 | 0.430 ± 0.255 | 0.26 | 0.666 ± 0.482 | −1.009 ± 0.531 | 5.00 ± 6.19 | 0.0114 ± 0.0307 | 0.0058 ± 0.0065 | 0.0064 |
| gapboth | 0.238 ± 0.160 | 0.174 | 0.809 ± 0.299 | −0.480 ± 0.390 | −0.65 ± 4.65 | 0.0443 ± 0.0229 | 0.0094 ± 0.0045 | 0.0045 |
| Gdiff | 0.178 ± 0.237 | 0.265 | −0.094 ± 0.406 | −0.422 ± 0.522 | 2.00 ± 6.53 | −0.0402 ± 0.0264 | 0.0068 ± 0.0066 | 0.0064 |
| Cdiff | −0.207 ± 0.214 | 0.232 | 0.192 ± 0.440 | 0.636 ± 0.578 | −9.31 ± 6.63 | 0.0256 ± 0.0374 | 0.0140 ± 0.0062 | 0.0062 |
| gapdiff | 0.384 ± 0.319 | 0.347 | −0.286 ± 0.599 | −1.057 ± 0.779 | 11.31 ± 9.30 | −0.0659 ± 0.0458 | −0.0072 ± 0.0091 | 0.0089 |
