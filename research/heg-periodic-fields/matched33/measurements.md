# All matched 128 measurements

Use [the predeclared tests](plan.md) and [compact result](three.json). All estimates are µHa/e unless dimensionless. S means the shared trial. L means the frozen local update. Each card has eight chains. Check runs contribute no production draws. Shift is the independent translation seed. Warnings on short checks are retained.

| Batch / trial | Seed | Shift | Burn | Requested / retained | E | L − S by price | Flags | s |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| [1 G10 check](batch1/fresh128G10test.json) | 95200200 | — | 128 | 256/256 | excluded | — | B value, gainPrice influence, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 25.8 |
| [1 G11 check](batch1/fresh128G11test.json) | 95200201 | — | 128 | 256/256 | excluded | — | E lagLimit, T lagLimit, V lagLimit, B lagLimit, price lagLimit, priceForm lagLimit, weak0 lagLimit, reverse lagLimit, baseline lagLimit, gain lagLimit, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 28.3 |
| [1 G10](batch1/fresh128G10.json) | 94200200 | — | 4096 | 32768/32768 | −29221.524 ± 0.330 | 0.0334 ± 0.0092 | weak0 start, reverse start | 616.1 |
| [1 G11](batch1/fresh128G11.json) | 94200201 | — | 4096 | 32768/32768 | −29221.256 ± 0.551 | 0.0218 ± 0.0088 | none | 558.1 |
| [1 C10 check](batch1/directC10test.json) | 95400210 | 95700210 | 128 | 256/256 | excluded | — | reverse lagLimit, E influence, B influence, gain influence, gainPrice influence, ratio splitRhat, Bragg splitRhat | 20.5 |
| [1 C11 check](batch1/directC11test.json) | 95400211 | 95700211 | 128 | 256/256 | excluded | — | price lagLimit, weak1 time, weak1 value, gainPrice influence, E splitRhat, Bragg splitRhat | 21.9 |
| [1 C10](batch1/directC10.json) | 94400210 | 94700210 | 4096 | 32768/32768 | −29221.002 ± 0.351 | 0.0240 ± 0.0068 | none | 671.2 |
| [1 C11](batch1/directC11.json) | 94400211 | 94700211 | 4096 | 32768/32768 | −29221.319 ± 0.220 | 0.0143 ± 0.0069 | price time | 684.0 |
| [2 G10 check](batch2/fresh128G10test.json) | 95200300 | — | 128 | 256/256 | excluded | — | Bragg lagLimit, gainPrice influence, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 21.6 |
| [2 G11 check](batch2/fresh128G11test.json) | 95200301 | — | 128 | 256/256 | excluded | — | gain lagLimit, gainPrice influence, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 21.1 |
| [2 G10](batch2/fresh128G10.json) | 94200300 | — | 4096 | 32768/32768 | −29221.269 ± 0.369 | 0.0221 ± 0.0080 | none | 544.7 |
| [2 G11](batch2/fresh128G11.json) | 94200301 | — | 4096 | 32768/32768 | −29220.650 ± 0.402 | 0.0102 ± 0.0059 | none | 542.3 |
| [2 C10 check](batch2/directC10test.json) | 95400310 | 95700310 | 128 | 256/256 | excluded | — | T lagLimit, V lagLimit, B lagLimit, price lagLimit, weak0 value, reverse value, E influence, B influence, gain influence, gainPrice influence, ratio splitRhat, E splitRhat, Bragg splitRhat | 24.4 |
| [2 C11 check](batch2/directC11test.json) | 95400311 | 95700311 | 128 | 256/256 | excluded | — | E time, B influence, ratio splitRhat, E splitRhat, Bragg splitRhat | 24.1 |
| [2 C10](batch2/directC10.json) | 94400310 | 94700310 | 4096 | 32768/32768 | −29220.848 ± 0.338 | 0.0161 ± 0.0086 | none | 647.2 |
| [2 C11](batch2/directC11.json) | 94400311 | 94700311 | 4096 | 32768/32768 | −29220.947 ± 0.363 | 0.0164 ± 0.0055 | none | 689.7 |
| [3 G10 check](batch3/fresh128G10test.json) | 95200400 | — | 128 | 256/256 | excluded | — | T lagLimit, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 20.2 |
| [3 G11 check](batch3/fresh128G11test.json) | 95200401 | — | 128 | 256/256 | excluded | — | price lagLimit, gainPrice lagLimit, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 16.1 |
| [3 G10](batch3/fresh128G10.json) | 94200400 | — | 4096 | 32768/32768 | −29220.789 ± 0.446 | 0.0401 ± 0.0084 | B value | 539.8 |
| [3 G11](batch3/fresh128G11.json) | 94200401 | — | 4096 | 32768/32768 | −29220.595 ± 0.538 | 0.0027 ± 0.0073 | B time | 543.5 |
| [3 C10 check](batch3/directC10test.json) | 95400410 | 95700410 | 128 | 256/256 | excluded | — | T lagLimit, V lagLimit, B lagLimit, Bragg lagLimit, price lagLimit, gainPrice influence, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 20.6 |
| [3 C11 check](batch3/directC11test.json) | 95400411 | 95700411 | 128 | 256/256 | excluded | — | weak0 lagLimit, weak1 lagLimit, reverse lagLimit, gain lagLimit, E weight, T weight, V weight, B weight, Bragg weight, price weight, priceForm weight, weak0 weight, weak1 weight, reverse weight, baseline weight, E influence, B influence, gain influence, gainPrice influence, ratio splitRhat, weights splitRhat, Bragg splitRhat | 19.1 |
| [3 C10](batch3/directC10.json) | 94400410 | 94700410 | 4096 | 32768/32768 | −29221.032 ± 0.346 | 0.0207 ± 0.0096 | none | 672.6 |
| [3 C11](batch3/directC11.json) | 94400411 | 94700411 | 4096 | 32768/32768 | −29221.086 ± 0.363 | 0.0243 ± 0.0105 | none | 705.3 |

## Production diagnostics

Energy influence variance in (µHa/e)², autocorrelation time in cycles. ESS/s uses the entire card wall time. The fraction is the signed weight ESS divided by count, before time dependence. The largest absolute normalized weight and maximum single-point share of squared influence refer to different quantities. Share uses the four monitored tests E, B, raw and price. The R-hat column takes the maximum over signed influences. See cards for the original amplitude-ratio, weight, energy and Bragg checks.

| Job | Var | Time | ESS/s | Fraction | Sign | Max weight | Share | R-hat | Longest hold |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| [1 G10](batch1/fresh128G10.json) | 1243.4 | 3.63 | 14.67 | 0.9887 | 1.0 | 4e-05 | 0.0046 | 1.00136 | 12 |
| [1 G11](batch1/fresh128G11.json) | 1217.5 | 3.68 | 15.97 | 0.9894 | 1.0 | 4.1e-05 | 0.0066 | 1.00219 | 13 |
| [1 C10](batch1/directC10.json) | 1296.3 | 2.79 | 17.52 | 0.6212 | 0.98963 | 0.001301 | 0.0232 | 1.00134 | 20 |
| [1 C11](batch1/directC11.json) | 1289.8 | 2.79 | 17.19 | 0.6496 | 0.99324 | 0.000993 | 0.0509 | 1.00125 | 15 |
| [2 G10](batch2/fresh128G10.json) | 1220.9 | 3.5 | 17.2 | 0.9894 | 1.0 | 4e-05 | 0.0096 | 1.00096 | 13 |
| [2 G11](batch2/fresh128G11.json) | 1205.2 | 3.51 | 17.19 | 0.9897 | 1.0 | 4e-05 | 0.0039 | 1.00158 | 14 |
| [2 C10](batch2/directC10.json) | 1311.4 | 2.9 | 17.43 | 0.6548 | 0.99334 | 0.000604 | 0.0214 | 1.00213 | 13 |
| [2 C11](batch2/directC11.json) | 1338.4 | 2.56 | 18.54 | 0.648 | 0.99139 | 0.000642 | 0.0655 | 1.00061 | 15 |
| [3 G10](batch3/fresh128G10.json) | 1238.1 | 3.75 | 16.17 | 0.9902 | 1.0 | 3.9e-05 | 0.0052 | 1.00126 | 18 |
| [3 G11](batch3/fresh128G11.json) | 1237.0 | 3.82 | 15.8 | 0.9901 | 1.0 | 4.2e-05 | 0.0108 | 1.00169 | 11 |
| [3 C10](batch3/directC10.json) | 1246.5 | 2.85 | 17.07 | 0.6681 | 0.99723 | 0.00033 | 0.009 | 1.00154 | 15 |
| [3 C11](batch3/directC11.json) | 1332.4 | 2.8 | 16.59 | 0.6097 | 0.99058 | 0.001942 | 0.0244 | 1.00166 | 11 |

## Paired results and split checks

Time means early minus late and start means uniform minus ordered. Raw and price gains share each path. Retain all chains.

| Job | E time | E start | Balance | Balance time | Raw L − S | Price time | Price start |
| --- | --- | --- | --- | --- | --- | --- | --- |
| [1 G10](batch1/fresh128G10.json) | −0.457 ± 0.582 | −0.528 ± 0.680 | −8.60 ± 4.61 | 6.79 ± 15.42 | 0.0145 ± 0.0409 | −0.0243 ± 0.0163 | −0.0031 ± 0.0199 |
| [1 G11](batch1/fresh128G11.json) | 0.091 ± 0.793 | 1.036 ± 1.112 | −6.04 ± 7.47 | −29.94 ± 19.09 | 0.1345 ± 0.0411 | −0.0083 ± 0.0204 | −0.0296 ± 0.0153 |
| [1 C10](batch1/directC10.json) | 1.126 ± 0.535 | −0.427 ± 0.736 | −12.41 ± 10.16 | −3.27 ± 12.27 | 0.0053 ± 0.0443 | −0.0216 ± 0.0126 | 0.0111 ± 0.0142 |
| [1 C11](batch1/directC11.json) | −1.750 ± 0.623 | −0.153 ± 0.472 | 3.17 ± 2.52 | 25.60 ± 12.49 | 0.0575 ± 0.0605 | 0.0149 ± 0.0173 | 0.0064 ± 0.0147 |
| [2 G10](batch2/fresh128G10.json) | −0.797 ± 0.814 | −0.093 ± 0.796 | −2.95 ± 6.17 | 11.23 ± 13.74 | −0.0052 ± 0.0220 | 0.0004 ± 0.0195 | 0.0203 ± 0.0152 |
| [2 G11](batch2/fresh128G11.json) | 0.766 ± 0.689 | −0.026 ± 0.869 | 3.00 ± 6.44 | 4.15 ± 17.78 | −0.0026 ± 0.0461 | −0.0079 ± 0.0233 | 0.0176 ± 0.0105 |
| [2 C10](batch2/directC10.json) | −0.472 ± 0.704 | −0.185 ± 0.727 | −5.22 ± 6.49 | −0.61 ± 15.66 | 0.0002 ± 0.0486 | 0.0437 ± 0.0255 | 0.0044 ± 0.0185 |
| [2 C11](batch2/directC11.json) | −0.087 ± 0.366 | 0.353 ± 0.771 | 6.24 ± 6.06 | −8.77 ± 10.29 | −0.0141 ± 0.0470 | −0.0392 ± 0.0182 | 0.0127 ± 0.0107 |
| [3 G10](batch3/fresh128G10.json) | −0.302 ± 0.378 | 0.416 ± 0.948 | 20.20 ± 4.77 | 18.78 ± 13.98 | 0.0605 ± 0.0387 | 0.0057 ± 0.0117 | 0.0057 ± 0.0180 |
| [3 G11](batch3/fresh128G11.json) | −0.743 ± 0.997 | 1.192 ± 1.055 | 12.86 ± 8.17 | −18.12 ± 5.92 | 0.0211 ± 0.0466 | 0.0245 ± 0.0189 | 0.0074 ± 0.0159 |
| [3 C10](batch3/directC10.json) | −0.663 ± 0.750 | 0.267 ± 0.740 | 13.10 ± 9.85 | 3.12 ± 14.79 | 0.0328 ± 0.0402 | 0.0113 ± 0.0146 | −0.0160 ± 0.0197 |
| [3 C11](batch3/directC11.json) | −0.573 ± 0.939 | −0.450 ± 0.764 | −4.29 ± 9.89 | 11.55 ± 17.13 | −0.0448 ± 0.0558 | −0.0042 ± 0.0226 | −0.0355 ± 0.0174 |

## Launches

* Batch 1 used [index 11593b732](https://github.com/jjoshua2/open-problems/tree/11593b73295f1712d9248ae80767c095f4d6428f) with research pin 986670bb2. Native [input and build receipt](batch1/receipt.json) and [manifest](b1.sha256). Wall 46:59.63, 2.439 CPU core hours, peak 266380 KiB. [Endpoint probes](points1.json) timed separately.

* Batch 2 used [index a5c182255](https://github.com/jjoshua2/open-problems/tree/a5c1822556cacfbd392b71d524f0823fb15f3bee) with research pin 986670bb2. Native [input and build receipt](batch2/receipt.json) and [manifest](b2.sha256). Wall 42:15.40, 2.353 CPU core hours, peak 262800 KiB. [Endpoint probes](points2.json) timed separately.

* Batch 3 used [index e79ab95bf](https://github.com/jjoshua2/open-problems/tree/e79ab95bf56b428bcf84aa237e029fc67bc4adaa) with research pin bcf4ff03a. Native [input and build receipt](batch3/receipt.json) and [manifest](b3.sha256). Wall 42:41.03, 2.366 CPU core hours, peak 267680 KiB. [Endpoint probes](points3.json) timed separately.
