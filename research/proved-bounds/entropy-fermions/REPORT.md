# Floors for the Hubbard and t-J models from one cluster and one entropy condition

Energy per site, hopping t = 1. The method is that of `../entropy` (kagome and other magnets), carried over to electrons: every floor holds for
all densities (through a chemical potential) and for every periodic or antiperiodic cell that is large enough; cells with open edges inherit it.

## In short

| Model | n | Best energy | Floor before, gap | Floor here, gap |
|---|---|---|---|---|
| t-J, J = 0.4 | 7/8 | 8 x 8 -0.66554216 | -0.745801 (registered), 12.1% | -0.709289, 6.6% |
| Hubbard U = 12 | 7/8 | 6 x 48 -0.63156 | -0.771288 (sums of squares), 22.1% | -0.728281, 15.3% |
| Hubbard U = 12, t2 = -0.3 | 7/8 | 6 x 48 -0.6118 | -0.812268 (sums of squares), 32.8% | -0.758114, 23.9% |
| Hubbard U = 12, t2 = 0.25 | 7/8 | 6 x 48 -0.6669 | -0.814130 (sums of squares), 22.1% | -0.803895, 20.5% |
| Hubbard U = 15 | 5/6 | 12 x 12 -0.6669 | -0.862572 (sums of squares), 29.3% | -0.782977, 17.4% |
| Hubbard U = 8 | 7/8 | 16 x 16 -0.760115 | -0.890577 (sums of squares), 17.2% | -0.874033, 15.0% |
| Hubbard U = 8 | 15/16 | 16 x 16 -0.640529 | -0.776168 (sums of squares), 21.2% | -0.750220, 17.1% |
| Hubbard U = 8, t2 = -0.2 | 7/8 | 16 x 16 -0.7466 | -0.884772 (sums of squares), 18.5% | -0.867060, 16.1% |
| Hubbard U = 8, t2 = -0.3 | 7/8 | 16 x 16 -0.7375 | -0.951900 (sums of squares), 29.1% | -0.899932, 22.0% |
| Hubbard U = 8 | 1 | large tori -0.5247 | -0.586802 (sums of squares), 11.8% | -0.579707, 10.5% |
| Hubbard chain U = 8 | 5/6 | 24 sites, open -0.563100 | none | -0.586338, 4.1% |

29 cells get their first floor: the open t-J cells (J = 0.4, 0.35, 1/3), the open Hubbard cells (step 6 of the proof; 4 x 16 and 4 x 8 with one open direction from the certificates of `../fermions`) and square_50_P_21_8.
Trial cells are marked in `floors.csv` and in the table below: hold them back.

<!-- results -->
## Certificates

E0/V >= value + mu n for all densities, proved by `check.py`.

| Certificate | Model | Sites of C | T | value | mu | Floor at n0 | n0 | Sides at least |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| tj04 | t-J, J = 2/5 | 10 | 0.04222 | -2.2281138 | 1.7358 | -0.709289 | 7/8 | 7 |
| tj04_box8 | t-J, J = 2/5 | 8 | 0.06705 | -2.2714982 | 1.7701 | -0.722661 | 7/8 | 5 |
| chain_U8 | Hubbard chain, U = 8 | 7 | 0.05502 | -1.6267540 | 1.2485 | -0.586338 | 5/6 | open chain |
| tj033 | t-J, J = 1/3 | 8 | 0.0672 | -2.6332525 | 2.23 | -0.438097 | 63/64 | 5 |
| tj035 | t-J, J = 7/20 | 8 | 0.06152 | -2.4580736 | 2.0278 | -0.599257 | 11/12 | 5 |
| U12 | Hubbard U = 12, t2 = 0 | 8 | 0.07136 | -2.7306303 | 2.2884 | -0.728281 | 7/8 | 5 |
| U12_tm03 | Hubbard U = 12, t2 = -3/10 | 8 | 0.08108 | -2.5707632 | 2.0716 | -0.758114 | 7/8 | 5 |
| U8 | Hubbard U = 8, t2 = 0 | 8 | 0.1044 | -2.6074073 | 1.981 | -0.874033 | 7/8 | 5 |
| U8_tm02 | Hubbard U = 8, t2 = -1/5 | 8 | 0.1112 | -2.3266471 | 1.6681 | -0.867060 | 7/8 | 5 |
| U15_7 | Hubbard U = 15, t2 = 0 | 7 | 0.06989 | -2.6673100 | 2.2612 | -0.782977 | 5/6 | 5 |
| U8_tm03_7 | Hubbard U = 8, t2 = -3/10 | 7 | 0.1022 | -2.2626570 | 1.5574 | -0.899932 | 7/8 | 5 |
| U12_tp025_7 | Hubbard U = 12, t2 = 1/4 | 7 | 0.1098 | -3.3060449 | 2.8596 | -0.803895 | 7/8 | 5 |
| U8_n1 | Hubbard U = 8, t2 = 0 | 8 | 0.1537 | -4.5797061 | 4.0 | -0.579707 | 1 | 5 |

## Cells

117 cells get a better floor than the registry (23:51 UTC) and `../fermions` (sums of squares) have; `floors.csv` lists all.

| Cell | Best energy | Registered | Sums of squares | New floor | Gap | From |
|---|---:|---:|---:|---:|---:|---|
| Hubbard/chain_24_O_10_8 | -0.563099 |  |  | -0.586338 | 4.1% | chain_U8 |
| Hubbard/rectangular-10x16_160_O_70_8 | -0.71626 |  |  | -0.874033 | 22.0% | U8 |
| Hubbard/rectangular-10x16_160_P_70_8_t12_-0.2 | -0.743400 | -1.15434 | -0.884772 | -0.867060 | 16.6% | U8_tm02 |
| Hubbard/rectangular-12x16_192_O_84_8 | -0.72212 |  |  | -0.874033 | 21.0% | U8 |
| Hubbard/rectangular-12x16_192_P_84_8 | -0.756200 | -0.958592 | -0.890577 | -0.874033 | 15.6% | U8 |
| Hubbard/rectangular-12x16_192_P_84_8_t12_-0.2 | -0.744000 | -1.14994 | -0.884772 | -0.867060 | 16.5% | U8_tm02 |
| Hubbard/rectangular-14x16_224_P_98_8 | -0.758299 | -0.958592 | -0.890577 | -0.874033 | 15.3% | U8 |
| Hubbard/rectangular-16x32_512_P_224_8 | -0.752095 | -0.958592 | -0.890577 | -0.874033 | 16.2% | U8 |
| Hubbard/rectangular-16x32_512_P_224_8_t12_-0.2 | -0.7371 | -1.149784 | -0.884772 | -0.867060 | 17.6% | U8_tm02 |
| Hubbard/rectangular-4x16_64_O_28_8 | -0.685369 |  |  | -0.874033 | 27.5% | U8 |
| Hubbard/rectangular-4x16_64_PO_26_2 | -1.285265 |  |  | -1.455766 | 13.3% | ../fermions box4_U8_n0875 + free on 4x32 |
| Hubbard/rectangular-4x16_64_PO_26_8 | -0.853 |  |  | -1.023687 | 20.0% | ../fermions box4_U8_n0875 on 4x32 |
| Hubbard/rectangular-4x16_64_PO_28_2 | -1.261187 |  |  | -1.444585 | 14.5% | ../fermions box4_U8_n0875 + free on 4x32 |
| Hubbard/rectangular-4x16_64_PO_28_8 | -0.750832 |  |  | -0.908293 | 21.0% | ../fermions box4_U8_n0875 on 4x32 |
| Hubbard/rectangular-4x16_64_PO_30_2 | -1.219906 |  |  | -1.423705 | 16.7% | ../fermions box4_U8_n0875 + free on 4x32 |
| Hubbard/rectangular-4x16_64_PO_30_8 | -0.637875 |  |  | -0.792900 | 24.3% | ../fermions box4_U8_n0875 on 4x32 |
| Hubbard/rectangular-4x16_64_PO_32_2 | -1.171078 |  |  | -1.376335 | 17.5% | ../fermions box4_U8_n1 + free on 4x32 |
| Hubbard/rectangular-4x16_64_PO_32_8 | -0.514421 |  |  | -0.601620 | 17.0% | ../fermions box4_U8_n1 on 4x32 |
| Hubbard/rectangular-4x8_32_PO_14_8 | -0.736390 |  |  | -0.908293 | 23.3% | ../fermions box4_U8_n0875 on 4x16 |
| Hubbard/rectangular-6x16_96_O_42_8 (trial cell, hold back) | -0.70307 |  |  | -0.874033 | 24.3% | U8 |
| Hubbard/rectangular-6x16_96_P_42_8 | -0.759349 | -0.958592 | -0.890577 | -0.874033 | 15.1% | U8 |
| Hubbard/rectangular-6x32_192_P_84_8 | -0.754454 | -0.958592 | -0.890577 | -0.874033 | 15.8% | U8 |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.1 | -0.620599 | -1.046766 | -0.784948 | -0.738225 | 19.0% | U12 + U12_tm03 |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.2 | -0.6187 | -1.133571 | -0.798608 | -0.748169 | 20.9% | U12 + U12_tm03 |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.3 | -0.619 | -1.210319 | -0.812268 | -0.758114 | 22.5% | U12_tm03 |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.35 | -0.620200 | -1.254032 | -0.819098 | -0.778482 | 25.5% | U12_tm03 + sums of squares |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.4 | -0.622 | -1.29784 | -0.825927 | -0.798851 | 28.4% | U12_tm03 + sums of squares |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.45 | -0.624 | -1.341493 | -0.832757 | -0.819219 | 31.3% | U12_tm03 + sums of squares |
| Hubbard/rectangular-6x48_288_P_120_8 | -0.82606 | -1.032758 | -0.966849 | -0.956574 | 15.8% | U8 |
| Hubbard/rectangular-6x48_288_P_126_12 | -0.63156 | -0.958593 | -0.771288 | -0.728281 | 15.3% | U12 |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.1 | -0.622028 | -1.046963 | -0.784948 | -0.738225 | 18.7% | U12 + U12_tm03 |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.2 | -0.615782 | -1.13356 | -0.798608 | -0.748169 | 21.5% | U12 + U12_tm03 |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.3 | -0.6118 | -1.209698 | -0.812268 | -0.758114 | 23.9% | U12_tm03 |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.35 | -0.613499 | -1.253563 | -0.819098 | -0.778482 | 26.9% | U12_tm03 + sums of squares |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.4 | -0.6162 | -1.297428 | -0.825927 | -0.798851 | 29.6% | U12_tm03 + sums of squares |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.45 | -0.620200 | -1.3408 | -0.832757 | -0.819219 | 32.1% | U12_tm03 + sums of squares |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.05 | -0.636951 | -1.016828 | -0.779857 | -0.743404 | 16.7% | U12 + U12_tp025_7 |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.1 | -0.643207 | -1.075063 | -0.788425 | -0.758527 | 17.9% | U12 + U12_tp025_7 |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.15 | -0.649999 | -1.127384 | -0.796993 | -0.773650 | 19.0% | U12 + U12_tp025_7 |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.2 | -0.657689 | -1.177831 | -0.805561 | -0.788772 | 19.9% | U12 + U12_tp025_7 |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.25 | -0.6669 | -1.228333 | -0.814130 | -0.803895 | 20.5% | U12_tp025_7 |
| Hubbard/rectangular-6x48_288_P_126_8 | -0.754349 | -0.958592 | -0.890577 | -0.874033 | 15.9% | U8 |
| Hubbard/rectangular-6x48_288_P_132_8 | -0.680006 | -0.884425 | -0.814304 | -0.791491 | 16.4% | U8 |
| Hubbard/rectangular-6x64_384_P_168_8 | -0.754192 | -0.958592 | -0.890577 | -0.874033 | 15.9% | U8 |
| Hubbard/rectangular-8x10_80_P_35_8_t12_-0.2 | -0.742699 | -1.149594 | -0.884772 | -0.867060 | 16.7% | U8_tm02 |
| Hubbard/rectangular-8x12_96_P_42_8_t12_-0.2 | -0.7456 | -1.146609 | -0.884772 | -0.867060 | 16.3% | U8_tm02 |
| Hubbard/rectangular-8x16_128_O_56_8 | -0.71309 |  |  | -0.874033 | 22.6% | U8 |
| Hubbard/rectangular-8x16_128_O_60_8 | -0.60188 |  |  | -0.750220 | 24.6% | U8 |
| Hubbard/rectangular-8x16_128_P_56_8 | -0.7568 | -0.958592 | -0.890577 | -0.874033 | 15.5% | U8 |
| Hubbard/rectangular-8x16_128_P_56_8_t12_-0.2 | -0.7419 | -1.145674 | -0.884772 | -0.867060 | 16.9% | U8_tm02 |
| Hubbard/rectangular-8x18_144_P_63_8_t12_-0.2 | -0.7421 | -1.146556 | -0.884772 | -0.867060 | 16.8% | U8_tm02 |
| Hubbard/rectangular-8x20_160_P_70_8_t12_-0.2 | -0.7433 | -1.144587 | -0.884772 | -0.867060 | 16.7% | U8_tm02 |
| Hubbard/rectangular-8x24_192_P_84_8 | -0.754599 | -0.958592 | -0.890577 | -0.874033 | 15.8% | U8 |
| Hubbard/rectangular-8x24_192_P_84_8_t12_-0.2 | -0.742300 | -1.145882 | -0.884772 | -0.867060 | 16.8% | U8_tm02 |
| Hubbard/rectangular-8x32_256_P_112_8 | -0.7547 | -0.958592 | -0.890577 | -0.874033 | 15.8% | U8 |
| Hubbard/rectangular-8x32_256_P_112_8_t12_-0.2 | -0.742 | -1.145627 | -0.884772 | -0.867060 | 16.9% | U8_tm02 |
| Hubbard/rectangular-8x48_384_P_176_8 | -0.678749 | -0.884425 | -0.814304 | -0.791491 | 16.6% | U8 |
| Hubbard/square_100_PA_50_8 |  | -0.736093 | -0.586802 | -0.579707 |  | U8_n1 |
| Hubbard/square_100_P_50_8 |  | -0.586188 | -0.586802 | -0.579707 |  | U8_n1 |
| Hubbard/square_1024_P_448_8 | -0.758727 | -0.958592 | -0.890577 | -0.874033 | 15.2% | U8 |
| Hubbard/square_1024_P_448_8_t12_-0.2 | -0.7476 | -1.148814 | -0.884772 | -0.867060 | 16.0% | U8_tm02 |
| Hubbard/square_144_PA_72_8 |  | -0.736093 | -0.586802 | -0.579707 |  | U8_n1 |
| Hubbard/square_144_P_60_10 | -0.76179 | -1.032759 | -0.914710 | -0.890103 | 16.8% | U12 + U8 |
| Hubbard/square_144_P_60_15 | -0.6669 | -1.032759 | -0.862572 | -0.782977 | 17.4% | U15_7 |
| Hubbard/square_144_P_60_6 | -0.92516 | -1.174422 | -1.087026 | -1.081889 | 16.9% | U8 + sums of squares |
| Hubbard/square_144_P_63_8 | -0.757471 | -0.958592 | -0.890577 | -0.874033 | 15.4% | U8 |
| Hubbard/square_144_P_63_8_t12_-0.2 | -0.74425 | -1.147402 | -0.884772 | -0.867060 | 16.5% | U8_tm02 |
| Hubbard/square_144_P_72_8 |  | -0.736093 | -0.586802 | -0.579707 |  | U8_n1 |
| Hubbard/square_196_PA_98_8 |  | -0.736093 | -0.586802 | -0.579707 |  | U8_n1 |
| Hubbard/square_196_P_98_8 |  | -0.736093 | -0.586802 | -0.579707 |  | U8_n1 |
| Hubbard/square_256_O_112_8 | -0.728 |  |  | -0.874033 | 20.1% | U8 |
| Hubbard/square_256_O_112_8_t12_-0.2 | -0.7097 |  |  | -0.867060 | 22.2% | U8_tm02 |
| Hubbard/square_256_PA_107_8 | -0.823329 | -1.028122 | -0.962082 | -0.951416 | 15.6% | U8 |
| Hubbard/square_256_PA_128_8 |  | -0.736093 | -0.586802 | -0.579707 |  | U8_n1 |
| Hubbard/square_256_P_106_8 | -0.837877 | -1.041819 | -0.976383 | -0.966892 | 15.4% | U8 |
| Hubbard/square_256_P_108_8 | -0.811984 | -1.014216 | -0.947781 | -0.935939 | 15.3% | U8 |
| Hubbard/square_256_P_109_8 | -0.798962 | -1.000310 | -0.933480 | -0.920462 | 15.2% | U8 |
| Hubbard/square_256_P_110_8 | -0.785301 | -0.986404 | -0.919179 | -0.904986 | 15.2% | U8 |
| Hubbard/square_256_P_111_8 | -0.771957 | -0.972498 | -0.904878 | -0.889509 | 15.2% | U8 |
| Hubbard/square_256_P_112_6 | -0.865923 | -1.121368 | -1.025665 | -1.017394 | 17.5% | U8 + sums of squares |
| Hubbard/square_256_P_112_8 | -0.760115 | -0.958592 | -0.890577 | -0.874033 | 15.0% | U8 |
| Hubbard/square_256_P_112_8_t12_-0.1 | -0.737 | -1.054585 | -0.887674 | -0.870546 | 18.1% | U8 + U8_tm02 |
| Hubbard/square_256_P_112_8_t12_-0.2 | -0.7466 | -1.150578 | -0.884772 | -0.867060 | 16.1% | U8_tm02 |
| Hubbard/square_256_P_112_8_t12_-0.3 | -0.73752 | -1.244663 | -0.951925 | -0.899933 | 22.0% | U8_tm03_7 |
| Hubbard/square_256_P_113_8 | -0.744552 | -0.944685 | -0.876276 | -0.858556 | 15.3% | U8 |
| Hubbard/square_256_P_114_6 | -0.840579 | -1.100806 | -1.002655 | -0.993208 | 18.2% | U8 + sums of squares |
| Hubbard/square_256_P_114_8 | -0.730384 | -0.930779 | -0.861974 | -0.843080 | 15.4% | U8 |
| Hubbard/square_256_P_115_8 | -0.715837 | -0.916873 | -0.847673 | -0.827603 | 15.6% | U8 |
| Hubbard/square_256_P_116_8 | -0.701353 | -0.902967 | -0.833372 | -0.812127 | 15.8% | U8 |
| Hubbard/square_256_P_117_8 | -0.68678 | -0.889061 | -0.819071 | -0.796650 | 16.0% | U8 |
| Hubbard/square_256_P_118_8 | -0.672148 | -0.875155 | -0.804770 | -0.781173 | 16.2% | U8 |
| Hubbard/square_256_P_120_8 | -0.640529 | -0.847342 | -0.776168 | -0.750220 | 17.1% | U8 |
| Hubbard/square_256_P_128_8 |  | -0.736093 | -0.586802 | -0.579707 |  | U8_n1 |
| Hubbard/square_36_O_16_8 | -0.657306 |  |  | -0.846519 | 28.8% | U8 |
| Hubbard/square_36_O_17_8 | -0.559900 |  |  | -0.736463 | 31.5% | U8 |
| Hubbard/square_36_PA_18_8 |  | -0.736093 | -0.586802 | -0.579707 |  | U8_n1 |
| Hubbard/square_36_P_12_4 (trial cell, hold back) | -1.184099 | -1.40525 |  | -1.393371 | 17.7% | U8 + free |
| Hubbard/square_36_P_24_4 (trial cell, hold back) | 0.1492561 | -0.464134 |  | -0.373187 | 350.0% | U8_n1 + free |
| Hubbard/square_400_P_175_8_t12_-0.2 | -0.74382 | -1.145645 | -0.884772 | -0.867060 | 16.6% | U8_tm02 |
| Hubbard/square_50_P_21_8 | -0.823276 |  |  | -0.943368 | 14.6% | U8 |
| Hubbard/square_576_P_252_8_t12_-0.2 | -0.74585 | -1.149845 | -0.884772 | -0.867060 | 16.3% | U8_tm02 |
| Hubbard/square_64_O_28_8 (trial cell, hold back) | -0.69952 |  |  | -0.874033 | 24.9% | U8 |
| Hubbard/square_64_O_31_8 | -0.532260 |  |  | -0.688314 | 29.3% | U8 |
| Hubbard/square_64_PA_32_8 |  | -0.736093 | -0.586802 | -0.579707 |  | U8_n1 |
| Hubbard/square_64_P_28_8_t12_-0.2 | -0.75058 | -1.053347 | -0.884772 | -0.867060 | 15.5% | U8_tm02 |
| tJ/rectangular-4x8_32_O_h4_J0.4 | -0.592143 |  |  | -0.687067 | 16.0% | tj04 |
| tJ/rectangular-6x16_96_PO_h8_J0.35 | -0.547083 |  |  | -0.598650 | 9.4% | tj035 |
| tJ/rectangular-6x8_48_O_h6_J0.4 | -0.606277 |  |  | -0.693948 | 14.5% | tj04 |
| tJ/rectangular-8x10_80_O_h10_J0.4 | -0.6178 |  |  | -0.699206 | 13.2% | tj04 |
| tJ/rectangular-8x12_96_O_h12_J0.4 | -0.62188 |  |  | -0.700466 | 12.6% | tj04 |
| tJ/square_144_O_h18_J0.4 | -0.63032 |  |  | -0.703701 | 11.6% | tj04 |
| tJ/square_18_P_h2_J0.4 |  | -0.720190 |  | -0.698076 |  | tj04_box8 |
| tJ/square_26_P_h2_J0.4 |  | -0.657149 |  | -0.637560 |  | tj04_box8 |
| tJ/square_26_P_h4_J0.4 |  | -0.798991 |  | -0.773722 |  | tj04_box8 |
| tJ/square_64_O_h1_J0.333333 | -0.380098 |  |  | -0.419542 | 10.4% | tj033 |
| tJ/square_64_O_h8_J0.4 | -0.61212 |  |  | -0.697270 | 13.9% | tj04 |
| tJ/square_64_P_h8_J0.4 | -0.665542 | -0.745801 |  | -0.709289 | 6.6% | tj04 |
<!-- end of results -->

## Proof

Notation: C = {0} + A is a set of sites of the square lattice, c = {0} the site at the origin, A lies in the half plane "before" 0 (y < 0, or y = 0 and x < 0).
i is the inversion x -> -x. V is the number of sites of the cell, N the number of electrons, n = N / V.

1. **Averaged state.** Let psi be a ground state of the cell with N_up and N_down electrons. For each symmetry g of the infinite square lattice (translations,
   rotations, mirrors) the images of the sites of C are distinct sites of the cell. psi has a marginal on them, which g carries back to C. On an antiperiodic cell an
   electron operator that is moved across the seam changes its sign; with these signs every hopping has the same form in the frame of C, because C does not wind around the cell.
   Average over g, and over spin rotations. The result rho is even, keeps the electron number, is invariant under spin rotations, and rho on R equals rho on hR
   whenever R and hR are parts of C and h is a symmetry of the lattice. psi and the cell need not have any symmetry of their own.
2. **Energy.** Let K be an operator on C whose average over g is the energy per site: site terms with weights that add up to 1, bonds with weights that add up to the number
   of bonds per site (2 nearest, 2 diagonal), plus operators X on R minus the same X on hR. Then tr K rho = E0 / V. All operators are even and invariant under spin rotations.
3. **Entropy condition.** A, c and i(A) are disjoint, also on the cell in every orientation (checked). Weak monotonicity gives
   S(A + c) - S(A) + S(iA + c) - S(iA) >= 0. For electrons this is the usual inequality for spins: put the modes in the order A, c, iA (creation operators in this order, tensor factors in this
   order). psi has a definite number of electrons, so means of odd operators vanish, and then each of the four marginals is an ordinary partial trace of one matrix: strings of signs only occur
   in odd operators. i is a symmetry of the lattice, so the average of S(iA + c) - S(iA) over g equals that of S(A + c) - S(A); S(c|A) is concave in the state. Hence S(c|A) >= 0 in rho.
4. **Certificate.** For any T > 0, any mu and any even Hermitian L on A, let M be the average of (mu N_C / |C| - K) / T + L over the symmetries of C (N_C: electrons on C). Then
   E0 / V >= mu n - T ln lambda_max(Y), Y = D ln[e^L](tr_c e^M), that is Y_ij = R_ij (l_i - l_j) / (e^{l_i} - e^{l_j}) in the eigenbasis of L with R = tr_c e^M.
   Reason: tr K rho - mu n >= that - T S(c|A) = T [tr rho ln rho - tr rho (M - L + ln rho_A)] >= -T ln tr exp(M - L + ln rho_A) (Gibbs), and
   g(s) = tr exp(M - L + ln s) is concave (Lieb) and homogeneous of degree one, hence g(rho_A) <= tr[g'(e^L) rho_A] <= lambda_max(Y).
5. **All densities.** M, L and Y do not contain n. So one certificate gives E0(N_up, N_down) / V >= value + mu n for every cell that is large enough, for all N_up and N_down.
6. **Open edges.** Take ground states of open patches, tile a torus with them (two copies in every open direction are enough), reflected so that neighbours are mirror images, and turn the spins of every patch by an independent random
   rotation. This is a trial state with density n for the torus. Hopping between patches has mean zero (each patch has a definite number of electrons), and so has S.S (independent rotations).
   Hence E(open) / V has the floor of the torus. In the t-J model -J n_i n_j / 4 on the seams has the mean -(J/4) n_i^2, n_i the mean density at the edge site i, so
   E(open) >= V floor + (J/8) sum_i m_i n_i^2, m_i the number of open edges at site i. We use the least value of this sum for the given number of electrons
   (n_i = min(1, t / m_i) at the edges, 1 inside). With one open direction (PO) the torus keeps the length of the cell in the other one. The first side
   of the name is taken as the periodic one. This was inferred: the best energies of the 4 x 16 PO cells at U = 2 lie 0.04 to 0.06 below the mean-field energy of a cylinder with circumference 4, the usual
   correlation energy, but 0.12 to 0.14 below that of a cylinder with circumference 16. For the floors of electrons at U = 8 and for t-J the other reading would give the same or a better floor.
   The same step turns the certificates of `../fermions` into floors for open Hubbard cells (`open_cells.py`).
7. **Between couplings.** At fixed electron numbers E0 is concave in (U, t2), and it does not decrease with U. Straight lines between floors of one cell are floors. Ends of such lines are
   our certificates, the exact energy at U = 0, and for t2 != 0 also the floors of `../fermions` at another coupling (named in the column "From"; copied from there, not proved again here).

## Basis

Multiplets of (electron number, spin) are labelled by coupling paths: sites are added one after the other as empty, single (spin 1/2) or double. The exchange of two neighbouring sites
(c_j <-> c_j+1) acts as minus the exchange of two spins on two singles, as +1 on two equal sites, and as a plain exchange otherwise. All cluster operators are carried to the first sites by such exchanges.
`check_algebra.py` compares this with explicit matrices of 4^n and 3^n states: exchanges, hopping, S.S, n n, on-site terms at all distances and in both orders, and marginals (n = 3, 4; error 1e-15).

## Rounding errors (check.py)

The same budget as in `../entropy/REPORT.md` (points a to h): each exchange costs 8 u of the Frobenius norm, all sums are counted, L is defined by its computed eigenvectors, the largest eigenvalue of Y is
proved with a Cholesky factor. Changes: the matrix elements of the hopping contain sqrt 2 (3 u more per term); the chemical potential adds a multiple of the identity to every sector; tr_c 1 = 4 (Hubbard) or 3 (t-J).
Floors are rounded down to 1e-7, table entries to 1e-6.

## Checks

- `check_algebra.py`: exchanges, hopping, S.S, n n, on-site terms and marginals in the path basis against explicit matrices with sign strings (3 and 4 sites, both models): 1e-15.
- `exact.py`: exact ground states of cells with 9 to 12 sites (tilted 10-site torus, 3 x 3 and 3 x 4 with periodic and antiperiodic directions, open shells, N_up != N_down), marginals averaged over all
  translations, point operations, ground states and spin rotations. tr K rho = E0/V to all 9 printed digits with nonzero X (t-J with 5 and 6 sites, Hubbard with U = 8, t2 = -0.2),
  S(c|A) >= 0 and floor < E0/V whenever the cluster fits. On 3 x 3 sites with a unique ground state S(c|A) = 0 exactly, as it must be for a pure state on A + c + iA. Where the
  cluster does not fit, S(c|A) can be negative (-0.46 for six sites on 3 x 3): the geometry check is needed. Logs in `logs/`.
- `fullspace.py`: the whole certificate evaluated with explicit matrices of 4^5 states (coupling paths only read X and L), for clusters without symmetry and with eight symmetries: agrees with check.py
  to 1e-7 (1e-5 in one case, where the counted error at tiny eigenvalues of L costs that much); the proved value is always the lower one.
- `occupation.py`: the certificate once more in the occupation basis, by sectors (N_up, N_down), with its own signs, spin multiplets, exchanges and marginals. It reaches the real certificates:

  | Certificate | value, check.py | value, occupation.py |
  |---|---:|---:|
  | tj04_box8 (8 t-J sites) | -2.2714982 | -2.271497994 |
  | tj035 (8 t-J sites) | -2.4580736 | -2.458073303 |
  | chain_U8 (7 Hubbard sites) | -1.6267540 | -1.626751260 |
  | U15_7 (7 Hubbard sites) | -2.6673100 | -2.667309866 |
  | U12_tp025_7 (7 Hubbard sites, t2 = 1/4) | -3.3060449 | -3.306044756 |
  | U8 (8 Hubbard sites) | -2.6074073 | -2.607406550 |
  | U12_tm03 (8 Hubbard sites, t2 = -3/10; L after 14 steps, now 20) | -2.5725731 | -2.572572229 |

- `exact18.py`: the ground state of the 18-site torus with two holes (t-J, J = 0.4, 1.97 million states) against the 8-site certificate, which fits this cell:
  E0/V = -0.659043 (N_up = N_down = 8, residual 5e-9), floor -0.698076, 5.9% below. The same code gives the energies of `exact.py` on 10 sites with 2 and 4 holes to 13 digits.
- No floor lies above a best known energy (`replay.py` asserts it).

## How the numbers were found

- `run.py` iterates X, L, ln T and mu together (Anderson acceleration, 12 stored steps). 25 to 40 steps from a cold start. Starting from the solution at another coupling was worse than a cold start.
  The step length for X matters: with 8 Hubbard sites 0.52 ran away, 0.35 to 0.4 converged.
- Sectors whose weight is below e^-50 are left out of the search (not of the proof).
- Shapes at U = 8 (search values, 6 sites, floor at half filling / at n = 7/8): the best sixth site next to (-1,0), (0,-1), (-1,-1), (1,-1), (0,0) is (0,-2): -0.6305 / -0.9393; all others lie
  0.02 to 0.06 lower. So the site below 0 should have all its four neighbours. Then (-1,-2), then (1,-2): 3 x 3 sites without a corner, which has a mirror through the opposite corner.
- For t-J with 10 sites (-2,-1) and (0,-3) are the best further pair of the three mirror-symmetric ones (-0.7072 against -0.7092 for (-2,0), (1,-3) after 14 steps).

## What failed, or gave little

- **Moderate coupling needs all eight sites.** Search values at U = 8, n = 7/8 with 6, 7, 8 sites: -0.9393, -0.9034, -0.8741. The sums of squares of `../fermions` give -0.8906, so only the last one is better.
  At half filling 5, 6, 7, 8 sites give -0.7889, -0.6307, -0.5980, -0.5797 against -0.5868. The aim, half of the present gap, is reached for t-J only.
- **Weak coupling.** U = 4, n = 7/8: six sites give -1.278 against -1.161. Not pursued.
- **Large negative t2.** Six sites at U = 12, t2 = -0.5: -0.908 against -0.8396. With t2 every cluster loses more than without. The floors for t2 = -0.35 to -0.45 are lines to the sums of squares at -0.5.
- **Starting from another coupling** (U = 12 to U = 8): the iteration ran away first and then needed as many steps as a cold start.
- **Rings of 4 sites**: the 3 x 3 clusters do not fit (0,-2 and 0,2 meet). Eight-site shapes that fit exist, for example (-1,0), (0,-1), (-1,-1), (1,-1), (-1,-2), (-2,-1), (-2,-2); not run. The certificates `box4_*` of `../fermions`
  hold on 4 x L tori, and by step 6 on the cells 4 x 16 and 4 x 8 with one open direction: their first floors come from there (`open_cells.py`).

## Unchecked

- check.py and the search share the routines of the path basis. The second program (`occupation.py`) confirmed the seven certificates of the table above. It was not run on tj04 (10 t-J sites), U12, U8_tm02, U8_n1 (8 Hubbard sites), U8_tm03_7
  and tj033, which use the same code (80 seconds each with 8 Hubbard sites, once `replay.py` has left L in `build/`).
- The certificates do not store L (as large as X); the checker computes it again in a fixed number of steps, so the last digits of a floor can differ on another machine. Any L gives a valid floor. With the
  OpenBLAS kernels of two older processors the value of U15_7 moved by 3e-7 and 8e-7, that of tj035 not at all; not tried with 8 Hubbard sites. Registered numbers should keep some slack (1e-5). The number of steps matters: U12_tm03 rose from -0.759923 to -0.758113
  with 20 steps instead of 14 (entry `steps_L` of a certificate, 14 if it is missing). U12 and tj04 still have 14 steps, about 0.0003 below their search values.
- The accuracy of the library functions exp, sinh and sqrt is assumed (relative error below 1e-14).
- The sign of t2 follows H = -t sum - t2 sum_diagonal. It was not compared with the benchmark's code here, only with its energies: at n = 7/8 they fall towards positive t2 (U = 12: -0.6158 at -0.2, -0.6316 at 0,
  -0.6577 at 0.2), as they must in this convention, where the mean of cos kx cos ky over the occupied states is positive below half filling.
- Best energies, registered floors and the floors of `../fermions` were copied, not recomputed.
- Nobody else has read the proof.

## Replay

    python3 replay.py                     every certificate, then floors.csv (2 to 4 minutes for each large one)
    python3 replay.py table               only the table, from certificates/floors.json
    python3 check.py certificates/U12.npz -v
    python3 check_algebra.py 4            path basis against explicit matrices (seconds)
    python3 exact.py certificates/small/tj5.npz certificates/small/U8_5.npz      exact cells (2 minutes)
    python3 fullspace.py certificates/small/*.npz                                explicit 4^5 matrices (1 minute)
    python3 occupation.py certificates/tj04_box8.npz certificates/chain_U8.npz   second evaluation in the occupation basis (15 s)
    python3 exact18.py 2 certificates/tj04_box8.npz                              18 sites, 2 holes (1.5 minutes)
    python3 open_cells.py                                                        open Hubbard cells from the certificates of ../fermions (1 minute)
    python3 run.py U12 hubbard 12,0 7/8 box8 34 T=.09 mu=2.3 alpha=.35           a new search (10 minutes)

## Files

| file | content |
|---|---|
| paths.py, words.cpp | multiplets of electrons on ordered sites, exchanges of neighbours, marginals, local operators |
| lattices.py, models.py | square lattice and chain, Hubbard and t-J Hamiltonians |
| search.py, run.py, export.py | the search and the certificate format |
| check.py | the proof from a certificate |
| replay.py, cells.csv, floors.csv | all cells of the benchmark, open edges, lines between couplings |
| open_cells.py, open.csv | open Hubbard cells from the certificates of `../fermions` through step 6 |
| check_algebra.py, exact.py, exact18.py, fullspace.py, occupation.py | tests against explicit matrices and exact ground states |
