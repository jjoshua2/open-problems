# Results

Energies in the instance's own units. For the Holstein rings the listed value comes from a truncated matrix, so it is an upper bound too.

## Both sides proved

| instance | lower | upper | gap |
| --- | ---: | ---: | ---: |
| QDot2D/harmonic_2_O_1_1_w0.01 | 0.07383504077636 | 0.07383504077638 | 2e-14 |
| QDot2D/harmonic_2_O_1_1_w0.015625 | 0.10340669931985 | 0.10340669931987 | 2e-14 |
| QDot2D/harmonic_2_O_1_1_w0.0277778 | 0.16067308349288 | 0.16067308349290 | 2e-14 |
| QDot2D/harmonic_2_O_1_1_w0.1 | 0.44079188801407 | 0.44079188801409 | 2e-14 |
| QDot2D/harmonic_2_O_1_1_w0.166667 | 0.66666666666666 | 0.66666666666668 | 2e-14 |
| QDot2D/harmonic_2_O_1_1_w0.25 | 0.93014057982889 | 0.93014057982891 | 2e-14 |
| QDot2D/harmonic_2_O_1_1_w0.28 | 1.02164401360051 | 1.02164401360053 | 2e-14 |
| Atom/Be_q0_s0_sto3g | -14.40365510806967 | -14.40365510806767 | 2e-12 |
| Atom/B_q0_s1_sto3g | -24.18926491710237 | -24.18926491710036 | 2e-12 |
| Atom/C_q0_s2_sto3g | -37.21873355063845 | -37.21873355063645 | 2e-12 |
| Atom/C_q1_s1_sto3g | -36.91165385874331 | -36.91165385874127 | 2e-12 |
| Atom/N_q0_s3_sto3g | -53.71901016259595 | -53.71901016259396 | 2e-12 |
| Atom/O_q0_s2_sto3g | -73.80415023325788 | -73.80415023325589 | 2e-12 |
| Atom/F_q0_s1_sto3g | -97.98650495873794 | -97.98650495873595 | 2e-12 |
| Atom/Ne_q0_s0_sto3g | -126.6045249968068 | -126.6045249968048 | 2e-12 |

Holstein rings, one electron, total energy in units of the hopping. The gap is taken to the lower of the proved and the listed upper value.

| instance | lower | upper (proved here) | listed | gap |
| --- | ---: | ---: | ---: | ---: |
| Holstein/chain_4_P_f1_w0.5_g0.707107 | -2.3921588152 | -2.3921588150 | -2.3921588 | 5.9e-11 |
| Holstein/chain_4_P_f1_w0.5_g1 | -2.8343490236 | -2.8343490234 | -2.8343490 | 8.0e-11 |
| Holstein/chain_4_P_f1_w0.5_g1.09545 | -3.0431017534 | -3.0431017532 | -3.0431018 | 8.4e-11 |
| Holstein/chain_6_P_f1_w1_g1 | -2.4714776643 | -2.4714776641 | -2.4714777 | 6.2e-11 |
| Holstein/chain_6_P_f1_w1_g1.41421 | -3.0007562311 | -3.0007562309 | -3.0007562 | 8.5e-11 |
| Holstein/chain_16_P_f1_w1_g1 | -2.4696847781 | -2.4696847708 | -2.4696848 | 7.3e-09 |
| Holstein/chain_32_P_f1_w1_g1 | -2.4696847745 | -2.4696846392 | -2.4696847 | 5.1e-08 |
| Holstein/chain_16_P_f1_w1_g1.41421 | -2.9988287616 | -2.9988273096 | -2.9988282 | 5.6e-07 |
| Holstein/chain_32_P_f1_w1_g1.41421 | -2.9988321803 | -2.9988224597 | -2.9988282 | 4.0e-06 |
| Holstein/chain_30_P_f1_w0.5_g0.574456 | -2.2294695215 | -2.2294692709 | -2.2294694 | 1.2e-07 |
| Holstein/chain_30_P_f1_w0.5_g0.812404 | -2.4833384218 | -2.4833339253 | -2.4833340 | 4.4e-06 |
| Holstein/chain_30_P_f1_w0.5_g0.994987 | -2.7772746528 | -2.7772701123 | -2.7772703 | 4.4e-06 |
| Holstein/chain_30_P_f1_w0.5_g1.14891 | -3.1518020995 | -3.1517937660 | -3.1517944 | 7.7e-06 |
| Holstein/chain_30_P_f1_w0.5_g1.28452 | -3.6542661498 | -3.6542448338 | -3.6542586 | 7.5e-06 |
| Holstein/chain_30_P_f1_w0.5_g1.40712 | -4.2381788301 | -4.2381681309 | -4.2381724 | 6.5e-06 |
| Holstein/chain_30_P_f1_w0.5_g1.51987 | -4.8526306518 | -4.8526178603 | -4.8526232 | 7.5e-06 |
| Holstein/chain_30_P_f1_w0.5_g1.62481 | -5.4808997573 | -5.4808903519 | -5.4808925 | 7.2e-06 |
| Holstein/chain_30_P_f1_w0.5_g1.72337 | -6.1170681750 | -6.1170635029 | -6.1170651 | 3.1e-06 |

<!-- everything below is written by table.py -->

## All floors proved here

620 cells whose best registered floor comes from this folder, or from a proof of this folder that other agents proved again with stricter error bounds (keys with CORRECTED, BOSE-BSOS) or sharpened (HEG..-ZPF) (registry at commit `75b69113be` of `research-index`; 1041 more cells have floors by others or by
methods kept elsewhere). The gap is the distance from the floor to the best energy we know, listed or ours; that energy is an upper value from sampling or
from a calculation, not proved here. `bounds.csv` has the same rows.

| system | cells | smallest gap | middle | largest | folders |
| --- | ---: | ---: | ---: | ---: | --- |
| Atoms | 8 | both sides proved, see above |  |  | `atoms-sto3g` |
| Holstein rings | 6 | both sides proved, see above |  |  | `holstein` |
| Heisenberg magnets | 71 | 1.0% | 2.5% | 10.0% | `entropy`, `squares-wide` |
| J1-J2 magnets | 95 | 0.03% | 1.7% | 10.8% | `chains`, `entropy`, `open-squares`, `square-range`, `squares-wide`, `squares` |
| Shastry-Sutherland magnets | 9 | 1.9% | 2.1% | 4.2% | `entropy` |
| Hubbard model | 175 | 0.58% | 9.5% | 24.3% | `entropy-fermions`, `fermions-cells`, `fermions-wide`, `fermions` |
| t-J model | 6 | 6.5% | 9.3% | 11.6% | `entropy-fermions` |
| Bose-Hubbard model | 8 | 0.48% | 2.6% | 4.4% | `bose-hubbard` |
| Transverse-field Ising model | 28 | 0.028% | 0.14% | 0.35% | `ising` |
| Electron gas in 3D | 167 | 5.0% | 11.5% | 32.2% | `dilute-gas` |
| Electron gas in 2D | 47 | 4.5% | 8.3% | 24.3% | `dilute-gas` |

### Heisenberg magnets (S.S per site)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| Heisenberg/honeycomb-7x7_98_P | -0.55393770 | -0.545967 | 1.5% | ENT-CORRECTED honeycomb14b |
| Heisenberg/kagome-2r3x2r3-4x4_576_P | -0.44599600 | -0.428720 | 4.0% | ENT16K-CORRECTED |
| Heisenberg/kagome-6x6_108_P | -0.44599600 | -0.436788 | 2.1% | ENT16K-CORRECTED |
| Heisenberg/kagome-8x8_192_P | -0.44599600 | -0.436252 | 2.2% | ENT16K-CORRECTED |
| Heisenberg/kagome-10x10_300_P | -0.44599600 | -0.435947 | 2.3% | ENT16K-CORRECTED |
| Heisenberg/kagome-12x12_432_P | -0.44599600 | -0.435813 | 2.3% | ENT16K-CORRECTED |
| Heisenberg/kagome-14x14_588_P | -0.44599600 | -0.435749 | 2.4% | ENT16K-CORRECTED |
| Heisenberg/kagome-16x16_768_P | -0.44599600 | -0.435210 | 2.5% | ENT16K-CORRECTED |
| Heisenberg/kagome-18x18_972_P | -0.44599600 | -0.432180 | 3.2% | ENT16K-CORRECTED |
| Heisenberg/kagome-20x20_1200_P | -0.44599600 | -0.428718 | 4.0% | ENT16K-CORRECTED |
| Heisenberg/kagome-24x24_1728_P | -0.44599600 | -0.428725 | 4.0% | ENT16K-CORRECTED |
| Heisenberg/kagome-28x28_2352_P | -0.44599600 | -0.428711 | 4.0% | ENT16K-CORRECTED |
| Heisenberg/shuriken_96_P | -0.44937860 | -0.440078 | 2.1% | ENT-CORRECTED shuriken14 |
| Heisenberg/shuriken_216_P | -0.44937860 | -0.439491 | 2.2% | ENT-CORRECTED shuriken14 |
| Heisenberg/shuriken_384_P | -0.44937860 | -0.439194 | 2.3% | ENT-CORRECTED shuriken14 |
| Heisenberg/square_36_O | -0.60861674 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_64_O | -0.62549012 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_64_P | -0.67649012 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_100_O | -0.63552704 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_100_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_144_O | -0.64218202 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_144_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_196_O | -0.64691779 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_196_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_256_O | -0.65045990 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_256_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_324_O | -0.65320911 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_324_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_400_O | -0.65540485 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_400_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_484_O | -0.65719897 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_484_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_576_O | -0.65869241 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_676_O | -0.65995493 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_676_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_784_O | -0.66103623 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_784_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_900_O | -0.66197271 | -0.655241 | 1.0% | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_900_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_1024_O | -0.66279165 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_1024_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_1296_O | -0.66415555 | -0.657523 | 1.0% | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_1296_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_1600_O | -0.66524575 | -0.658657 | 1.0% | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_1600_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_1936_O | -0.66613714 | -0.659565 | 1.0% | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_1936_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_2116_O | -0.66652453 | -0.659941 | 1.0% | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_2304_O | -0.66687955 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_2500_O | -0.66720609 | -0.660649 | 1.0% | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_2704_O | -0.66750745 | -0.660967 | 1.0% | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_2704_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_3136_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_3600_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_4096_O | -0.66891925 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_4096_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_6400_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_7744_P | -0.67502132 | none |  | SOS-W-STRICT70 |
| Heisenberg/square_9216_O | -0.67095611 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/square_16384_O | -0.67197347 | none |  | SOS-W-OPEN-STRICT38 |
| Heisenberg/triangular_108_P | -0.56844060 | -0.553150 | 2.8% | ENT16-CORRECTED |
| Heisenberg/triangular_144_P | -0.56844060 | -0.551477 | 3.1% | ENT16-CORRECTED |
| Heisenberg/triangular_256_O | -0.56844060 | -0.516680 | 10.0% | ENT16-CORRECTED |
| Heisenberg/triangular_300_P | -0.56844060 | -0.551691 | 3.0% | ENT16-CORRECTED |
| Heisenberg/triangular_324_P | -0.56844060 | -0.551703 | 3.0% | ENT16-CORRECTED |
| Heisenberg/triangular_576_P | -0.56844060 | -0.551602 | 3.1% | ENT16-CORRECTED |
| Heisenberg/triangular_768_P | -0.56844060 | -0.551553 | 3.1% | ENT16-CORRECTED |
| Heisenberg/triangular_900_P | -0.56844060 | -0.551528 | 3.1% | ENT16-CORRECTED |
| Heisenberg/triangular_1200_P | -0.56844060 | -0.551528 | 3.1% | ENT16-CORRECTED |
| Heisenberg/triangular_1728_P | -0.56844060 | -0.551525 | 3.1% | ENT16-CORRECTED |
| Heisenberg/triangular_1764_P | -0.56844060 | -0.551429 | 3.1% | ENT16-CORRECTED |

### J1-J2 magnets (S.S per site)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| J1J2/chain_100_P_0.1 | -0.42617290 | -0.425417 | 0.18% | CG |
| J1J2/chain_100_P_0.2 | -0.40912863 | -0.408573 | 0.14% | CG |
| J1J2/chain_100_P_0.3 | -0.39364312 | -0.393127 | 0.13% | CG |
| J1J2/chain_100_P_0.4 | -0.38089832 | -0.380389 | 0.13% | CG |
| J1J2/chain_100_P_0.6 | -0.38092268 | -0.380810 | 0.03% | CG |
| J1J2/honeycomb-7x7_98_P_0.2 | -0.45966370 | -0.453800 | 1.3% | ENT-CORRECTED honeycomb14_J2 |
| J1J2/rectangular-8x16_128_PO_0.5 | -0.50348508 | -0.495544 | 1.6% | SOS-W-OPEN-STRICT38 |
| J1J2/square_64_O_0.2 | -0.56543588 | -0.559387 | 1.1% | SOS-W-OPEN-STRICT38 |
| J1J2/square_64_O_0.5 | -0.49116955 | -0.483837 | 1.5% | SOS-W-OPEN-STRICT38 |
| J1J2/square_64_O_0.8 | -0.52764320 | -0.505461 | 4.4% | SOS-O |
| J1J2/square_64_P_0.1 | -0.63594788 | -0.633093 | 0.45% | SOS-W-STRICT70 |
| J1J2/square_64_P_0.2 | -0.59796841 | -0.594508 | 0.58% | SOS-W-STRICT70 |
| J1J2/square_64_P_0.3 | -0.56259273 | -0.558295 | 0.77% | SOS-W-STRICT70 |
| J1J2/square_64_P_0.4 | -0.53095523 | -0.525653 | 1.0% | SOS-W-STRICT70 |
| J1J2/square_64_P_0.5 | -0.50636739 | -0.498963 | 1.5% | SOS-W-STRICT70 |
| J1J2/square_64_P_0.6 | -0.50508913 | -0.481606 | 4.9% | SOS-W-STRICT-CHORD-J060 |
| J1J2/square_64_P_0.7 | -0.53386112 | -0.522091 | 2.3% | SOS-W-STRICT70 |
| J1J2/square_64_P_0.8 | -0.58993710 | -0.577310 | 2.2% | SOS `square8_4-5` |
| J1J2/square_64_P_0.9 | -0.65127141 | -0.637518 | 2.2% | SOS `square8_9-10` |
| J1J2/square_64_P_0.45 | -0.51745273 | -0.511331 | 1.2% | SOS-W-STRICT70 |
| J1J2/square_64_P_0.48 | -0.51059132 | -0.503485 | 1.4% | SOS-W-STRICT70 |
| J1J2/square_64_P_0.52 | -0.50291905 | -0.494370 | 1.7% | SOS-W-STRICT70 |
| J1J2/square_64_P_0.55 | -0.49901828 | -0.488820 | 2.1% | SOS-W-STRICT70 |
| J1J2/square_64_P_0.65 | -0.51115997 | -0.498312 | 2.6% | SOS-W-STRICT70 |
| J1J2/square_64_P_1 | -0.71509667 | -0.700508 | 2.1% | SOS `square8_1-1` |
| J1J2/square_100_O_0.2 | -0.57221721 | -0.565378 | 1.2% | SOS-W-OPEN-STRICT38 |
| J1J2/square_100_O_0.3 | -0.54368873 | -0.536227 | 1.4% | SOS-W-OPEN-STRICT38 |
| J1J2/square_100_O_0.4 | -0.51656776 | -0.509505 | 1.4% | SOS-W-OPEN-STRICT38 |
| J1J2/square_100_O_0.5 | -0.49470353 | -0.486248 | 1.7% | SOS-W-OPEN-STRICT38 |
| J1J2/square_100_O_0.6 | -0.49768724 | -0.467952 | 6.4% | SOS-W-OPEN-STRICT38 |
| J1J2/square_100_O_0.7 | -0.50067110 | -0.475092 | 5.4% | SOS-O |
| J1J2/square_100_O_0.8 | -0.54344630 | -0.517938 | 4.9% | SOS-O |
| J1J2/square_100_P_0.1 | -0.63586240 | -0.631365 | 0.71% | SOS `square10_1-10` |
| J1J2/square_100_P_0.2 | -0.59796841 | -0.592982 | 0.84% | SOS-W-STRICT70 |
| J1J2/square_100_P_0.3 | -0.56259273 | -0.556912 | 1.0% | SOS-W-STRICT70 |
| J1J2/square_100_P_0.4 | -0.53066435 | -0.524361 | 1.2% | SOS-W-STRICT70 |
| J1J2/square_100_P_0.5 | -0.50590456 | -0.497694 | 1.6% | SOS-W-STRICT70 |
| J1J2/square_100_P_0.6 | -0.49698542 | -0.478424 | 3.9% | SOS-W-STRICT70 |
| J1J2/square_100_P_0.7 | -0.53206631 | -0.519035 | 2.5% | SOS-W-STRICT70 |
| J1J2/square_100_P_0.8 | -0.58744463 | -0.574130 | 2.3% | SOS `square10_4-5` |
| J1J2/square_100_P_0.9 | -0.64824948 | -0.634170 | 2.2% | SOS `square10_9-10` |
| J1J2/square_100_P_0.44 | -0.51983482 | -0.512730 | 1.4% | SOS-W-STRICT70 |
| J1J2/square_100_P_0.45 | -0.51712744 | -0.510010 | 1.4% | SOS-W-STRICT70 |
| J1J2/square_100_P_0.46 | -0.51488286 | -0.507440 | 1.5% | SOS-W-STRICT70 |
| J1J2/square_100_P_0.48 | -0.51039371 | -0.502310 | 1.6% | SOS-W-STRICT70 |
| J1J2/square_100_P_0.55 | -0.49846731 | -0.486930 | 2.4% | SOS-W-STRICT70 |
| J1J2/square_100_P_0.65 | -0.51018052 | -0.494672 | 3.1% | SOS `square10_13-20` |
| J1J2/square_100_P_1 | -0.71157021 | -0.696700 | 2.1% | SOS `square10_1-1` |
| J1J2/square_100_P_1.2 | -0.84202849 | -0.825650 | 2.0% | SOS `square10_6-5` |
| J1J2/square_100_P_1.5 | -1.04200221 | -1.023710 | 1.8% | SOS `square10_3-2` |
| J1J2/square_144_O_0.2 | -0.57666175 | -0.568615 | 1.4% | SOS-W-OPEN-STRICT38 |
| J1J2/square_144_O_0.3 | -0.54710359 | -0.538843 | 1.5% | SOS-W-OPEN-STRICT38 |
| J1J2/square_144_O_0.4 | -0.51919317 | -0.511092 | 1.6% | SOS-W-OPEN-STRICT38 |
| J1J2/square_144_O_0.5 | -0.49689647 | -0.486715 | 2.1% | SOS-W-OPEN-STRICT38 |
| J1J2/square_144_O_0.6 | -0.50492856 | -0.467958 | 7.9% | SOS-W-OPEN-STRICT38 |
| J1J2/square_144_O_0.7 | -0.51296120 | -0.479893 | 6.9% | SOS-O |
| J1J2/square_144_O_0.8 | -0.58046278 | -0.523733 | 10.8% | SOS-W-OPEN-STRICT38 |
| J1J2/square_144_P_0.5 | -0.50590456 | -0.496989 | 1.8% | SOS-W-STRICT70 |
| J1J2/square_144_P_0.6 | -0.49805990 | -0.477150 | 4.4% | SOS `square12_3-5` |
| J1J2/square_144_P_0.44 | -0.51983482 | -0.512250 | 1.5% | SOS-W-STRICT70 |
| J1J2/square_144_P_0.45 | -0.51712744 | -0.509486 | 1.5% | SOS-W-STRICT70 |
| J1J2/square_144_P_0.46 | -0.51488286 | -0.506970 | 1.6% | SOS-W-STRICT70 |
| J1J2/square_144_P_0.48 | -0.51039371 | -0.501830 | 1.7% | SOS-W-STRICT70 |
| J1J2/square_144_P_0.52 | -0.50354636 | -0.492398 | 2.3% | SOS-W-PERIODIC-STRICT2 |
| J1J2/square_144_P_0.55 | -0.50000907 | -0.486294 | 2.8% | SOS `square12_11-20` |
| J1J2/square_196_P_0.4 | -0.53066435 | -0.523168 | 1.4% | SOS-W-STRICT70 |
| J1J2/square_196_P_0.5 | -0.50590456 | -0.496740 | 1.8% | SOS-W-STRICT70 |
| J1J2/square_196_P_0.6 | -0.50915750 | -0.477033 | 6.7% | SOS-R `J2_3-5` |
| J1J2/square_196_P_0.44 | -0.51983482 | -0.512000 | 1.5% | SOS-W-STRICT70 |
| J1J2/square_196_P_0.45 | -0.51712744 | -0.509268 | 1.5% | SOS-W-STRICT70 |
| J1J2/square_196_P_0.46 | -0.51488286 | -0.506750 | 1.6% | SOS-W-STRICT70 |
| J1J2/square_196_P_0.48 | -0.51039371 | -0.501590 | 1.8% | SOS-W-STRICT70 |
| J1J2/square_196_P_0.55 | -0.50395040 | -0.485938 | 3.7% | SOS-R `J2_11-20` |
| J1J2/square_256_P_0.5 | -0.50590456 | -0.496914 | 1.8% | SOS-W-STRICT70 |
| J1J2/square_256_P_0.6 | -0.50915750 | -0.476560 | 6.8% | SOS-R `J2_3-5` |
| J1J2/square_256_P_0.44 | -0.51983482 | -0.511880 | 1.6% | SOS-W-STRICT70 |
| J1J2/square_256_P_0.45 | -0.51712744 | -0.509121 | 1.6% | SOS-W-STRICT70 |
| J1J2/square_256_P_0.46 | -0.51488286 | -0.506620 | 1.6% | SOS-W-STRICT70 |
| J1J2/square_256_P_0.48 | -0.51039371 | -0.501470 | 1.8% | SOS-W-STRICT70 |
| J1J2/square_256_P_0.52 | -0.50512287 | -0.492156 | 2.6% | SOS-W-PERIODIC-STRICT2 |
| J1J2/square_256_P_0.55 | -0.50395040 | -0.485786 | 3.7% | SOS-R `J2_11-20` |
| J1J2/square_324_P_0.4 | -0.53066435 | -0.522900 | 1.5% | SOS-W-STRICT70 |
| J1J2/square_324_P_0.5 | -0.50590456 | -0.496590 | 1.9% | SOS-W-STRICT70 |
| J1J2/square_324_P_0.6 | -0.50915750 | -0.476520 | 6.8% | SOS-R `J2_3-5` |
| J1J2/square_324_P_0.44 | -0.51983482 | -0.511790 | 1.6% | SOS-W-STRICT70 |
| J1J2/square_324_P_0.45 | -0.51712744 | -0.509060 | 1.6% | SOS-W-STRICT70 |
| J1J2/square_324_P_0.46 | -0.51488286 | -0.506510 | 1.7% | SOS-W-STRICT70 |
| J1J2/square_324_P_0.48 | -0.51039371 | -0.501390 | 1.8% | SOS-W-STRICT70 |
| J1J2/square_324_P_0.55 | -0.50395040 | -0.485890 | 3.7% | SOS-R `J2_11-20` |
| J1J2/square_400_P_0.5 | -0.50590456 | -0.496799 | 1.8% | SOS-W-STRICT70 |
| J1J2/triangular_100_P_0.125 | -0.52839230 | -0.510721 | 3.5% | ENT16-CORRECTED |
| J1J2/triangular_108_P_0.125 | -0.52839230 | -0.512680 | 3.1% | ENT16-CORRECTED |
| J1J2/triangular_144_P_0.125 | -0.52839230 | -0.512180 | 3.2% | ENT16-CORRECTED |
| J1J2/triangular_196_P_0.125 | -0.52839230 | -0.510427 | 3.5% | ENT16-CORRECTED |
| J1J2/triangular_400_P_0.125 | -0.52839230 | -0.509561 | 3.7% | ENT16-CORRECTED |

### Shastry-Sutherland magnets (S.S per site)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| ShastrySutherland/square_64_P_J0.8_Jd1 | -0.45847830 | -0.449829 | 1.9% | ENT-CORRECTED shastry8_15 finite64 transfer |
| ShastrySutherland/square_100_P_J0.8_Jd1 | -0.45847830 | -0.449342 | 2.0% | ENT-CORRECTED shastry8_15 |
| ShastrySutherland/square_144_P_J0.7_Jd1 | -0.39956610 | -0.383594 | 4.2% | ENT-CORRECTED shastry7_15 |
| ShastrySutherland/square_144_P_J0.8_Jd1 | -0.45847830 | -0.449078 | 2.1% | ENT-CORRECTED shastry8_15 |
| ShastrySutherland/square_196_P_J0.8_Jd1 | -0.45847830 | -0.448929 | 2.1% | ENT-CORRECTED shastry8_15 |
| ShastrySutherland/square_256_P_J0.7_Jd1 | -0.39956610 | -0.386080 | 3.5% | ENT-CORRECTED shastry7_15 |
| ShastrySutherland/square_256_P_J0.8_Jd1 | -0.45847830 | -0.448881 | 2.1% | ENT-CORRECTED shastry8_15 |
| ShastrySutherland/square_324_P_J0.8_Jd1 | -0.45847830 | -0.448859 | 2.1% | ENT-CORRECTED shastry8_15 |
| ShastrySutherland/square_400_O_J0.8_Jd1 | -0.45847830 | -0.442928 | 3.5% | ENT-CORRECTED shastry8_15 |

### Hubbard model (t per site)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| Hubbard/chain_24_O_10_8 | -0.58634000 | -0.563100 | 4.1% | FENT-CORRECTED-FINAL |
| Hubbard/rectangular-4x8_32_PO_14_8 | -0.80634700 | -0.736391 | 9.5% | HUB-RANGE `P4x16_28_8` |
| Hubbard/rectangular-4x8_32_P_14_8 | -0.80142100 | -0.768337 | 4.3% | HUB-RANGE-2 `P4x8_14_8r` |
| Hubbard/rectangular-4x12_48_P_21_8 | -0.80588500 | -0.766200 | 5.2% | HUB-RANGE `P4x12_21_8` |
| Hubbard/rectangular-4x16_64_O_28_8 | -0.82100300 | -0.685370 | 19.8% | HUB-RANGE-2 `w7_U8` |
| Hubbard/rectangular-4x16_64_PO_26_2 | -1.45576600 | -1.285266 | 13.3% | FSOS `box4_U8_n0875` + `free`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_PO_26_8 | -1.02368700 | -0.853368 | 20.0% | FSOS `box4_U8_n0875`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_PO_28_2 | -1.44458500 | -1.261463 | 14.5% | FSOS `box4_U8_n0875` + `free`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_PO_28_8 | -0.90829300 | -0.750833 | 21.0% | FSOS `box4_U8_n0875`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_PO_30_2 | -1.42370500 | -1.220188 | 16.7% | FSOS `box4_U8_n0875` + `free`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_PO_30_8 | -0.79290000 | -0.638002 | 24.3% | FSOS `box4_U8_n0875`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_PO_32_2 | -1.37633500 | -1.171280 | 17.5% | FSOS `box4_U8_n1` + `free`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_PO_32_8 | -0.60162000 | -0.514422 | 17.0% | FSOS `box4_U8_n1`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_P_28_8 | -0.80634700 | -0.766455 | 5.2% | HUB-RANGE `P4x16_28_8` |
| Hubbard/rectangular-4x24_96_P_40_4 | -1.29670700 | -1.083196 | 19.7% | FSOS `box4_U8_n0875` + `free` |
| Hubbard/rectangular-6x16_96_P_42_8 | -0.83218900 | -0.760047 | 9.5% | HUB-RANGE `n6_U8` |
| Hubbard/rectangular-6x32_192_P_84_8 | -0.83290800 | -0.758635 | 9.8% | HUB-RANGE `n6_U8` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.1 | -0.71154000 | -0.630167 | 12.9% | HUB-RANGE-2 `n6_U12 + n6_U12_tm03` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.2 | -0.71460000 | -0.630562 | 13.3% | HUB-RANGE-2 `n6_U12 + n6_U12_tm03` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.3 | -0.71766100 | -0.633551 | 13.3% | HUB-RANGE-2 `n6_U12_tm03` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.4 | -0.73772000 | -0.638865 | 15.5% | HUB-RANGE-2 `n6_U12_tm03 + n6_U12_tm05` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.5 | -0.75777900 | -0.645703 | 17.4% | HUB-RANGE-2 `n6_U12_tm05` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.35 | -0.72769000 | -0.635717 | 14.5% | HUB-RANGE-2 `n6_U12_tm03 + n6_U12_tm05` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.45 | -0.74774900 | -0.641912 | 16.5% | HUB-RANGE-2 `n6_U12_tm03 + n6_U12_tm05` |
| Hubbard/rectangular-6x48_288_P_120_8 | -0.90772000 | -0.829878 | 9.4% | HUB-RANGE `n6_U8` |
| Hubbard/rectangular-6x48_288_P_126_8 | -0.83227700 | -0.758245 | 9.8% | HUB-RANGE `n6_U8` |
| Hubbard/rectangular-6x48_288_P_126_12 | -0.70779400 | -0.634373 | 11.6% | HUB-RANGE `n6_U12` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.1 | -0.71096200 | -0.626553 | 13.5% | HUB-RANGE-2 `n6_U12 + n6_U12_tm03` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.2 | -0.71413000 | -0.627429 | 13.8% | HUB-RANGE-2 `n6_U12 + n6_U12_tm03` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.3 | -0.71729800 | -0.630879 | 13.7% | HUB-RANGE-2 `n6_U12_tm03` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.4 | -0.73736000 | -0.638100 | 15.6% | HUB-RANGE-2 `n6_U12_tm03 + n6_U12_tm05` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.5 | -0.75742200 | -0.647068 | 17.1% | HUB-RANGE-2 `n6_U12_tm05` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.35 | -0.72732900 | -0.634579 | 14.6% | HUB-RANGE-2 `n6_U12_tm03 + n6_U12_tm05` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.45 | -0.74739100 | -0.642604 | 16.3% | HUB-RANGE-2 `n6_U12_tm03 + n6_U12_tm05` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.1 | -0.71755600 | -0.646221 | 11.0% | HUB-RANGE-2 `n6_U12_tp01` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.2 | -0.73946600 | -0.662622 | 11.6% | HUB-RANGE-2 `n6_U12_tp01 + n6_U12_tp025` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.05 | -0.71267500 | -0.639967 | 11.4% | HUB-RANGE-2 `n6_U12 + n6_U12_tp01` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.15 | -0.72851100 | -0.652986 | 11.6% | HUB-RANGE-2 `n6_U12_tp01 + n6_U12_tp025` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.25 | -0.75042100 | -0.673400 | 11.4% | HUB-RANGE-2 `n6_U12_tp025` |
| Hubbard/rectangular-6x48_288_P_132_8 | -0.75683300 | -0.682917 | 10.8% | HUB-RANGE `n6_U8` |
| Hubbard/rectangular-6x64_384_P_168_8 | -0.83290800 | -0.757965 | 9.9% | HUB-RANGE `n6_U8` |
| Hubbard/rectangular-8x10_80_P_35_8_t12_-0.2 | -0.79878100 | -0.743659 | 7.4% | HUB-RANGE-2 `P8x10_35_8_tp-0.2` |
| Hubbard/rectangular-8x12_96_P_42_8_t12_-0.2 | -0.81459600 | -0.747142 | 9.0% | HUB-RANGE-2 `n8_U8_tm02` |
| Hubbard/rectangular-8x16_128_O_56_8 | -0.81695600 | -0.713090 | 14.6% | HUB-RANGE-2 `w9_U8` |
| Hubbard/rectangular-8x16_128_O_60_8 | -0.70331900 | -0.601880 | 16.9% | HUB-RANGE-2 `n7_U8_n0933` |
| Hubbard/rectangular-8x16_128_P_56_8 | -0.82075400 | -0.759058 | 8.1% | HUB-RANGE-2 `w7_U8` |
| Hubbard/rectangular-8x16_128_P_56_8_t12_-0.2 | -0.81455800 | -0.743581 | 9.5% | HUB-RANGE-2 `n8_U8_tm02` |
| Hubbard/rectangular-8x18_144_P_63_8_t12_-0.2 | -0.81526200 | -0.742100 | 9.9% | HUB-RANGE-2 `n8_U8_tm02` |
| Hubbard/rectangular-8x20_160_P_70_8_t12_-0.2 | -0.81455600 | -0.743300 | 9.6% | HUB-RANGE-2 `n8_U8_tm02` |
| Hubbard/rectangular-8x24_192_P_84_8 | -0.82075400 | -0.757417 | 8.4% | HUB-RANGE-2 `w7_U8` |
| Hubbard/rectangular-8x24_192_P_84_8_t12_-0.2 | -0.81463500 | -0.743220 | 9.6% | HUB-RANGE-2 `n8_U8_tm02` |
| Hubbard/rectangular-8x32_256_P_112_8 | -0.82100300 | -0.757675 | 8.4% | HUB-RANGE-2 `w7_U8` |
| Hubbard/rectangular-8x32_256_P_112_8_t12_-0.2 | -0.81535500 | -0.742000 | 9.9% | HUB-RANGE-2 `n8_U8_tm02` |
| Hubbard/rectangular-8x48_384_P_176_8 | -0.74563600 | -0.681030 | 9.5% | HUB-RANGE-2 `w7_U8` |
| Hubbard/rectangular-10x16_160_O_70_8 | -0.81726600 | -0.716260 | 14.1% | HUB-RANGE-2 `w9_U8` |
| Hubbard/rectangular-10x16_160_P_70_8_t12_-0.2 | -0.81320200 | -0.743400 | 9.4% | HUB-RANGE-2 `n9_U8_tm02` |
| Hubbard/rectangular-12x16_192_O_84_8 | -0.81551500 | -0.722120 | 12.9% | HUB-RANGE-2 `w9_U8` |
| Hubbard/rectangular-12x16_192_P_84_8 | -0.81551500 | -0.758165 | 7.6% | HUB-RANGE-2 `w9_U8` |
| Hubbard/rectangular-12x16_192_P_84_8_t12_-0.2 | -0.81315600 | -0.744000 | 9.3% | HUB-RANGE-2 `n9_U8_tm02` |
| Hubbard/rectangular-14x16_224_P_98_8 | -0.81642100 | -0.758299 | 7.7% | HUB-RANGE-2 `w9_U8` |
| Hubbard/rectangular-16x32_512_P_224_8 | -0.81695600 | -0.756778 | 8.0% | HUB-RANGE-2 `w9_U8` |
| Hubbard/rectangular-16x32_512_P_224_8_t12_-0.2 | -0.81439600 | -0.739288 | 10.2% | HUB-RANGE-2 `n9_U8_tm02` |
| Hubbard/square_16_O_7_8 | -0.80486100 | none |  | HUB-RANGE `P8x8_28_8` |
| Hubbard/square_16_O_8_8 | -0.53564800 | none |  | HUB-RANGE `P8x8_32_8` |
| Hubbard/square_16_P_5_8 | -1.09710700 | none |  | HUB-RANGE `P4x4_5_8` |
| Hubbard/square_16_P_7_8 | -0.77310500 | none |  | HUB-RANGE `P4x4_7_8r` |
| Hubbard/square_36_O_16_8 | -0.79063200 | -0.657306 | 20.3% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_36_O_17_8 | -0.68806900 | -0.559900 | 22.9% | HUB-RANGE-2 `n7_U8_n0933` |
| Hubbard/square_36_PA_18_2 | -1.28395900 | none |  | HUB-RANGE-2 `n6_U4_n1 + free` |
| Hubbard/square_36_PA_18_4 | -0.90922800 | none |  | HUB-RANGE-2 `n6_U4_n1` |
| Hubbard/square_36_PA_18_6 | -0.72749800 | none |  | FSOS-W `mid_U6_n1` |
| Hubbard/square_36_PA_18_8 | -0.57950400 | none |  | FENT-CORRECTED-FINAL |
| Hubbard/square_36_P_18_2 | -1.16174000 | none |  | HUB-RANGE-2 `P6x6_18_2` |
| Hubbard/square_36_P_18_4 | -0.86945500 | none |  | HUB-RANGE-2 `P6x6_18_4` |
| Hubbard/square_36_P_18_6 | -0.66935300 | none |  | HUB-RANGE-2 `P6x6_18_6` |
| Hubbard/square_36_P_18_8 | -0.53537200 | none |  | HUB-RANGE-2 `P6x6_18_8r` |
| Hubbard/square_50_P_21_8 | -0.92556500 | -0.823276 | 12.4% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_64_O_31_8 | -0.63613900 | -0.532260 | 19.5% | HUB-RANGE-2 `n7_U8_n0933` |
| Hubbard/square_64_PA_32_2 | -1.23079600 | none |  | HUB-RANGE-2 `n7_U2_n1` |
| Hubbard/square_64_PA_32_4 | -0.90200100 | none |  | HUB-RANGE-2 `n7_U4_n1` |
| Hubbard/square_64_PA_32_6 | -0.68656700 | none |  | HUB-RANGE-2 `n7_U6_n1` |
| Hubbard/square_64_PA_32_8 | -0.54658000 | none |  | HUB-RANGE `n7_U8_n1` |
| Hubbard/square_64_PO_32_8 | -0.54658000 | none |  | HUB-RANGE `n7_U8_n1` |
| Hubbard/square_64_P_14_4 | -1.07805000 | -1.071478 | 0.61% | HUB-RANGE-2 `P8x8_14_4` |
| Hubbard/square_64_P_22_4 | -1.19611200 | -1.185808 | 0.87% | HUB-RANGE-2 `P8x8_22_4` |
| Hubbard/square_64_P_25_-4 | -2.43591900 | none |  | HUB-RANGE-2 `particle-hole P8x8_32_4` |
| Hubbard/square_64_P_25_-8 | -3.66064800 | none |  | HUB-RANGE `particle-hole P8x8_32_8` |
| Hubbard/square_64_P_25_4 | -1.14375300 | -1.131521 | 1.1% | HUB-RANGE-2 `P8x8_25_4` |
| Hubbard/square_64_P_25_8 | -0.94869800 | -0.916452 | 3.5% | HUB-RANGE-2 `P8x8_25_8` |
| Hubbard/square_64_P_28_-2 | -2.04765600 | none |  | HUB-RANGE-2 `particle-hole P8x8_32_2` |
| Hubbard/square_64_P_28_-4 | -2.62341900 | none |  | HUB-RANGE-2 `particle-hole P8x8_32_4` |
| Hubbard/square_64_P_28_-8 | -4.03564800 | none |  | HUB-RANGE `particle-hole P8x8_32_8` |
| Hubbard/square_64_P_28_4 | -1.04817600 | -1.015872 | 3.2% | HUB-RANGE `P8x8_28_4` |
| Hubbard/square_64_P_28_8_t12_-0.2 | -0.79852300 | -0.750580 | 6.4% | HUB-RANGE `P8x8_28_8_tp-0.2` |
| Hubbard/square_64_P_32_-4 | -2.87341900 | none |  | HUB-RANGE-2 `particle-hole P8x8_32_4` |
| Hubbard/square_64_P_32_-8 | -4.53564800 | none |  | HUB-RANGE `particle-hole P8x8_32_8` |
| Hubbard/square_64_P_32_2 | -1.17265600 | none |  | HUB-RANGE-2 `P8x8_32_2` |
| Hubbard/square_64_P_32_4 | -0.87341900 | none |  | HUB-RANGE-2 `P8x8_32_4` |
| Hubbard/square_64_P_32_6 | -0.68662400 | none |  | HUB-RANGE-2 `n7_U6_n1` |
| Hubbard/square_64_P_32_8 | -0.53564800 | none |  | HUB-RANGE `P8x8_32_8` |
| Hubbard/square_100_PA_50_2 | -1.23051500 | none |  | HUB-RANGE-2 `n7_U2_n1` |
| Hubbard/square_100_PA_50_4 | -0.89352800 | none |  | HUB-RANGE-2 `n9_U4_n1` |
| Hubbard/square_100_PA_50_6 | -0.68665100 | none |  | HUB-RANGE-2 `n7_U6_n1` |
| Hubbard/square_100_PA_50_8 | -0.54663900 | none |  | HUB-RANGE `n7_U8_n1` |
| Hubbard/square_100_P_40_4 | -1.13014300 | -1.112605 | 1.6% | HUB-RANGE-2 `P10x10_40_4` |
| Hubbard/square_100_P_50_4 | -0.89325800 | none |  | HUB-RANGE-2 `n9_U4_n1` |
| Hubbard/square_100_P_50_6 | -0.68662300 | none |  | HUB-RANGE-2 `n7_U6_n1` |
| Hubbard/square_100_P_50_8 | -0.54674100 | none |  | HUB-RANGE `n7_U8_n1` |
| Hubbard/square_144_PA_72_2 | -1.23051600 | none |  | HUB-RANGE-2 `n7_U2_n1` |
| Hubbard/square_144_PA_72_4 | -0.89320700 | none |  | HUB-RANGE-2 `n9_U4_n1` |
| Hubbard/square_144_PA_72_6 | -0.68657400 | none |  | HUB-RANGE-2 `n7_U6_n1` |
| Hubbard/square_144_PA_72_8 | -0.54658000 | none |  | HUB-RANGE `n7_U8_n1` |
| Hubbard/square_144_P_58_4 | -1.14149000 | -1.107648 | 3.1% | HUB-RANGE-2 `n11_U4_n0833` |
| Hubbard/square_144_P_60_2 | -1.30414100 | -1.296682 | 0.58% | HUB-RANGE-2 `P12x12_60_2` |
| Hubbard/square_144_P_60_4 | -1.10105300 | -1.077833 | 2.2% | HUB-RANGE-2 `P12x12_60_4` |
| Hubbard/square_144_P_60_6 | -0.98559000 | -0.929887 | 6.0% | HUB-RANGE-2 `n9_U6` |
| Hubbard/square_144_P_60_10 | -0.83280700 | -0.765174 | 8.8% | HUB-RANGE-2 `n7_U10_n0833` |
| Hubbard/square_144_P_60_15 | -0.73667500 | -0.668632 | 10.2% | HUB-RANGE-2 `n7_U15_n0833` |
| Hubbard/square_144_P_63_-2 | -2.10545600 | none |  | HUB-RANGE-2 `particle-hole n7_U2_n1` |
| Hubbard/square_144_P_63_-8 | -4.04658000 | -4.015900 | 0.76% | HUB-RANGE `particle-hole n7_U8_n1` |
| Hubbard/square_144_P_63_8 | -0.81288800 | -0.758252 | 7.2% | HUB-RANGE-2 `P12x12_63_8` |
| Hubbard/square_144_P_63_8_t12_-0.2 | -0.81315600 | -0.744250 | 9.3% | HUB-RANGE-2 `n9_U8_tm02` |
| Hubbard/square_144_P_72_4 | -0.89320700 | none |  | HUB-RANGE-2 `n9_U4_n1` |
| Hubbard/square_144_P_72_6 | -0.68662400 | none |  | HUB-RANGE-2 `n7_U6_n1` |
| Hubbard/square_144_P_72_8 | -0.54658000 | none |  | HUB-RANGE `n7_U8_n1` |
| Hubbard/square_196_PA_98_2 | -1.23053300 | none |  | HUB-RANGE-2 `n7_U2_n1` |
| Hubbard/square_196_PA_98_4 | -0.89346500 | none |  | HUB-RANGE-2 `n9_U4_n1` |
| Hubbard/square_196_PA_98_6 | -0.68666600 | none |  | HUB-RANGE-2 `n7_U6_n1` |
| Hubbard/square_196_PA_98_8 | -0.54678600 | none |  | HUB-RANGE `n7_U8_n1` |
| Hubbard/square_196_P_98_2 | -1.23076900 | none |  | HUB-RANGE-2 `n7_U2_n1` |
| Hubbard/square_196_P_98_4 | -0.89338200 | none |  | HUB-RANGE-2 `n9_U4_n1` |
| Hubbard/square_196_P_98_6 | -0.68674900 | none |  | HUB-RANGE-2 `n7_U6_n1` |
| Hubbard/square_196_P_98_8 | -0.54679600 | none |  | HUB-RANGE `n7_U8_n1` |
| Hubbard/square_256_O_112_8 | -0.81695600 | -0.728000 | 12.2% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_256_O_112_8_t12_-0.2 | -0.81439600 | -0.709700 | 14.8% | HUB-RANGE-2 `n9_U8_tm02` |
| Hubbard/square_256_PA_107_8 | -0.88693900 | -0.823329 | 7.7% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_256_PA_128_2 | -1.23066400 | none |  | HUB-RANGE-2 `n7_U2_n1` |
| Hubbard/square_256_PA_128_4 | -0.89355100 | none |  | HUB-RANGE-2 `n9_U4_n1` |
| Hubbard/square_256_PA_128_6 | -0.68680200 | none |  | HUB-RANGE-2 `n7_U6_n1` |
| Hubbard/square_256_PA_128_8 | -0.54694000 | none |  | HUB-RANGE `n7_U8_n1` |
| Hubbard/square_256_P_106_8 | -0.89949500 | -0.837877 | 7.4% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_256_P_108_8 | -0.87150200 | -0.811984 | 7.3% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_256_P_109_8 | -0.85750500 | -0.798962 | 7.3% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_256_P_110_8 | -0.84350900 | -0.785301 | 7.4% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_256_P_111_8 | -0.82951200 | -0.771957 | 7.5% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_256_P_112_-4 | -2.64320700 | none |  | HUB-RANGE-2 `particle-hole n9_U4_n1` |
| Hubbard/square_256_P_112_-8 | -4.04658000 | none |  | HUB-RANGE `particle-hole n7_U8_n1` |
| Hubbard/square_256_P_112_4 | -1.07393300 | -1.029162 | 4.4% | HUB-RANGE-2 `n9_U4` |
| Hubbard/square_256_P_112_6 | -0.92208700 | -0.865923 | 6.5% | HUB-RANGE-2 `n9_U6` |
| Hubbard/square_256_P_112_8 | -0.81551500 | -0.760115 | 7.3% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_256_P_112_8_t12_-0.1 | -0.81433600 | -0.744006 | 9.5% | HUB-RANGE-2 `n9_U8_tm02 + w9_U8` |
| Hubbard/square_256_P_112_8_t12_-0.2 | -0.81315600 | -0.746600 | 8.9% | HUB-RANGE-2 `n9_U8_tm02` |
| Hubbard/square_256_P_112_8_t12_-0.3 | -0.82157900 | -0.743157 | 10.6% | HUB-RANGE-2 `n7_U8_tm03` |
| Hubbard/square_256_P_113_8 | -0.80151900 | -0.744552 | 7.7% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_256_P_114_4 | -1.05609500 | -1.008494 | 4.7% | HUB-RANGE-2 `n9_U4` |
| Hubbard/square_256_P_114_6 | -0.89827400 | -0.840579 | 6.9% | HUB-RANGE-2 `n9_U6` |
| Hubbard/square_256_P_114_8 | -0.78752200 | -0.730384 | 7.8% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_256_P_115_8 | -0.77352500 | -0.715837 | 8.1% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_256_P_116_8 | -0.75952900 | -0.701353 | 8.3% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_256_P_117_8 | -0.74553200 | -0.686780 | 8.6% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_256_P_118_8 | -0.73153500 | -0.672310 | 8.8% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_256_P_120_8 | -0.70290600 | -0.641571 | 9.6% | HUB-RANGE-2 `n7_U8_n0933` |
| Hubbard/square_256_P_128_-4 | -2.89320700 | none |  | HUB-RANGE-2 `particle-hole n9_U4_n1` |
| Hubbard/square_256_P_128_-8 | -4.54658000 | none |  | HUB-RANGE `particle-hole n7_U8_n1` |
| Hubbard/square_256_P_128_2 | -1.23093300 | none |  | HUB-RANGE-2 `n7_U2_n1` |
| Hubbard/square_256_P_128_4 | -0.89320700 | none |  | HUB-RANGE-2 `n9_U4_n1` |
| Hubbard/square_256_P_128_6 | -0.68662400 | none |  | HUB-RANGE-2 `n7_U6_n1` |
| Hubbard/square_256_P_128_8 | -0.54658000 | none |  | HUB-RANGE `n7_U8_n1` |
| Hubbard/square_288_P_120_2 | -1.40317600 | -1.297741 | 8.1% | FSOS-W `mid_U4_n0875` + `free` |
| Hubbard/square_288_P_120_4 | -1.20555900 | -1.077835 | 11.9% | FSOS-W `mid_U4_n0875` |
| Hubbard/square_288_P_120_6 | -1.07156300 | -0.928890 | 15.4% | FSOS-W `mid_U4_n0875` + `mid_U8_n0875` |
| Hubbard/square_400_P_175_8_t12_-0.2 | -0.81384300 | -0.743820 | 9.4% | HUB-RANGE-2 `n9_U8_tm02` |
| Hubbard/square_576_P_252_8_t12_-0.2 | -0.81315800 | -0.745850 | 9.0% | HUB-RANGE-2 `n9_U8_tm02` |
| Hubbard/square_1024_P_448_8 | -0.81695600 | -0.758727 | 7.7% | HUB-RANGE-2 `w9_U8` |
| Hubbard/square_1024_P_448_8_t12_-0.2 | -0.81439600 | -0.747600 | 8.9% | HUB-RANGE-2 `n9_U8_tm02` |

### t-J model (t per site)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| tJ/rectangular-6x16_96_PO_h8_J0.35 | -0.59865000 | -0.547475 | 9.3% | FENT-CORRECTED |
| tJ/square_18_P_h2_J0.4 | -0.69807700 | none |  | FENT-CORRECTED |
| tJ/square_26_P_h2_J0.4 | -0.63756100 | none |  | FENT-CORRECTED |
| tJ/square_26_P_h4_J0.4 | -0.77372300 | none |  | FENT-CORRECTED |
| tJ/square_64_P_h8_J0.4 | -0.70878500 | -0.665542 | 6.5% | FENT-CORRECTED |
| tJ/square_144_O_h18_J0.4 | -0.70319600 | -0.630320 | 11.6% | FENT-CORRECTED |

### Bose-Hubbard model (J per site)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| BoseHubbard/square_64_P_b64_U8.5 | -1.56210800 | -1.544668 | 1.1% | BOSE-BSOS-STRICT8 |
| BoseHubbard/square_64_P_b64_U16.8 | -0.55921700 | -0.547830 | 2.1% | BOSE-BSOS-STRICT8 |
| BoseHubbard/square_64_P_b64_U17 | -0.54831900 | -0.538040 | 1.9% | BOSE-BSOS-STRICT8 |
| BoseHubbard/square_100_P_b100_U16 | -0.60717800 | -0.589720 | 3.0% | BOSE-BSOS-STRICT8 |
| BoseHubbard/square_100_P_b100_U20 | -0.43538300 | -0.433290 | 0.48% | BOSE-BSOS-STRICT8 |
| BoseHubbard/square_144_P_b144_U16.8 | -0.55723600 | -0.543200 | 2.6% | BOSE-BSOS-STRICT8 |
| BoseHubbard/square_256_P_b256_U16.8 | -0.56601700 | -0.541910 | 4.4% | BOSE-BSOS-STRICT8 |
| BoseHubbard/square_400_P_b400_U16.8 | -0.56317400 | -0.541820 | 3.9% | BOSE-BSOS-STRICT8 |

### Transverse-field Ising model (J per site)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| TFIsing/square_64_O_3 | -3.16687420 | -3.164199 | 0.085% | TFIS-RPC, interior: 8 x 8 torus |
| TFIsing/square_64_P_3.05 | -3.24626760 | -3.241646 | 0.14% | TFIS-RPC, sum of squares on 8 x 8 |
| TFIsing/square_100_O_3 | -3.17359870 | -3.169981 | 0.11% | TFIS-RPC, interior: 8 x 8 torus |
| TFIsing/square_121_O_2 | -2.40291350 | -2.400760 | 0.09% | TFIS-RPC, interior: 4 x 6 torus |
| TFIsing/square_121_O_2.5 | -2.75126910 | -2.742436 | 0.32% | TFIS-RPC, interior: 4 x 6 torus |
| TFIsing/square_121_O_2.8 | -3.00047280 | -2.991064 | 0.31% | TFIS-RPC, interior: 4 x 6 torus |
| TFIsing/square_121_O_2.9 | -3.08802630 | -3.080752 | 0.24% | TFIS-RPC, interior: line in h |
| TFIsing/square_121_O_3 | -3.17608960 | -3.172111 | 0.13% | TFIS-RPC, interior: 8 x 8 torus |
| TFIsing/square_121_O_3.1 | -3.26822620 | -3.264574 | 0.11% | TFIS-RPC, interior: line in h |
| TFIsing/square_121_O_3.2 | -3.36160330 | -3.357854 | 0.11% | TFIS-RPC, interior: line in h |
| TFIsing/square_121_O_3.5 | -3.64349110 | -3.641161 | 0.064% | TFIS-RPC, interior: 4 x 6 torus |
| TFIsing/square_121_O_4 | -4.12185280 | -4.120711 | 0.028% | TFIS-RPC, interior: 4 x 6 torus |
| TFIsing/square_144_O_2 | -2.41145920 | -2.409603 | 0.077% | TFIS-RPC, interior: 4 x 6 torus |
| TFIsing/square_144_O_2.5 | -2.75595150 | none |  | TFIS-RPC-OMITTED-O144 |
| TFIsing/square_144_O_3 | -3.17818390 | none |  | TFIS-RPC-OMITTED-O144 |
| TFIsing/square_144_O_3.5 | -3.64501430 | none |  | TFIS-RPC-OMITTED-O144 |
| TFIsing/square_144_O_4 | -4.12304240 | none |  | TFIS-RPC-OMITTED-O144 |
| TFIsing/square_256_P_3.05 | -3.24626760 | -3.239613 | 0.21% | TFIS-RPC, from the 8 x 8 torus |
| TFIsing/square_400_O_3 | -3.18759980 | -3.181970 | 0.18% | TFIS-RPC, interior: 8 x 8 torus |
| TFIsing/square_441_O_2 | -2.45295540 | -2.452194 | 0.031% | TFIS-RPC, interior: 4 x 6 torus |
| TFIsing/square_441_O_2.5 | -2.77918300 | -2.773465 | 0.21% | TFIS-RPC, interior: 4 x 6 torus |
| TFIsing/square_441_O_2.8 | -3.01795890 | -3.007377 | 0.35% | TFIS-RPC, interior: 4 x 6 torus |
| TFIsing/square_441_O_2.9 | -3.10295040 | -3.092937 | 0.32% | TFIS-RPC, interior: line in h |
| TFIsing/square_441_O_3 | -3.18828480 | -3.182493 | 0.18% | TFIS-RPC, interior: 8 x 8 torus |
| TFIsing/square_441_O_3.1 | -3.27949940 | -3.274079 | 0.17% | TFIS-RPC, interior: line in h |
| TFIsing/square_441_O_3.2 | -3.37244460 | -3.366729 | 0.17% | TFIS-RPC, interior: line in h |
| TFIsing/square_441_O_3.5 | -3.65234210 | -3.648733 | 0.099% | TFIS-RPC, interior: 4 x 6 torus |
| TFIsing/square_441_O_4 | -4.12872720 | -4.126940 | 0.043% | TFIS-RPC, interior: 4 x 6 torus |

### Electron gas in 3D (Ha per electron)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| HEG3D/bcc_27_P_27_0_30 | -0.02622949 | -0.022541 | 16.4% | HEG-ZPF-STRICT-CHORD29 |
| HEG3D/bcc_27_P_27_0_70 | -0.01185106 | -0.010693 | 10.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_27_P_27_0_90 | -0.00929055 | -0.008496 | 9.4% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_64_P_32_32_80 | -0.01039425 | -0.009442 | 10.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_64_P_32_32_90 | -0.00927385 | -0.008462 | 9.6% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_64_P_32_32_100 | -0.00837347 | -0.007696 | 8.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_64_P_32_32_125 | -0.00674201 | -0.006239 | 8.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_64_P_64_0_80 | -0.01039425 | -0.009442 | 10.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_64_P_64_0_90 | -0.00927385 | -0.008456 | 9.7% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_64_P_64_0_100 | -0.00837347 | -0.007696 | 8.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_64_P_64_0_125 | -0.00674201 | -0.006243 | 8.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_216_P_108_108_80 | -0.01038411 | -0.009376 | 10.7% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_216_P_108_108_90 | -0.00926527 | -0.008436 | 9.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_216_P_108_108_100 | -0.00836609 | -0.007659 | 9.2% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_216_P_108_108_125 | -0.00673664 | -0.006235 | 8.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_216_P_216_0_80 | -0.01038411 | -0.009391 | 10.6% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_216_P_216_0_90 | -0.00926527 | -0.008435 | 9.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_216_P_216_0_100 | -0.00836609 | -0.007658 | 9.2% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_216_P_216_0_125 | -0.00673664 | -0.006235 | 8.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_512_P_256_256_80 | -0.01038164 | -0.009384 | 10.6% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_512_P_256_256_90 | -0.00926319 | -0.008431 | 9.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_512_P_256_256_100 | -0.00836429 | -0.007656 | 9.3% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_512_P_256_256_125 | -0.00673533 | -0.006232 | 8.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_512_P_512_0_80 | -0.01038164 | -0.009389 | 10.6% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_512_P_512_0_90 | -0.00926319 | -0.008433 | 9.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_512_P_512_0_100 | -0.00836429 | -0.007658 | 9.2% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/bcc_512_P_512_0_125 | -0.00673533 | -0.006233 | 8.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_130_P_65_65_30 | -0.02671769 | -0.022694 | 17.7% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_130_P_65_65_40 | -0.02026623 | -0.017658 | 14.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_130_P_65_65_50 | -0.01635015 | -0.014478 | 12.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_130_P_65_65_60 | -0.01371506 | -0.012283 | 11.7% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_130_P_65_65_70 | -0.01181834 | -0.010675 | 10.7% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_130_P_65_65_80 | -0.01038693 | -0.009445 | 10.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_130_P_65_65_100 | -0.00836815 | -0.007670 | 9.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_136_P_85_51_30 | -0.02669737 | -0.022655 | 17.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_136_P_85_51_40 | -0.02026540 | -0.017636 | 14.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_136_P_85_51_50 | -0.01634954 | -0.014466 | 13.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_136_P_85_51_60 | -0.01371459 | -0.012276 | 11.7% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_136_P_85_51_70 | -0.01181796 | -0.010670 | 10.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_136_P_85_51_80 | -0.01038662 | -0.009442 | 10.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_137_P_137_0_30 | -0.02645750 | -0.022519 | 17.5% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_137_P_137_0_40 | -0.02020744 | -0.017575 | 15.0% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_137_P_137_0_50 | -0.01634083 | -0.014430 | 13.2% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_137_P_137_0_60 | -0.01371451 | -0.012252 | 11.9% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_137_P_137_0_70 | -0.01181790 | -0.010653 | 10.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_137_P_137_0_80 | -0.01038657 | -0.009428 | 10.2% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_137_P_137_0_100 | -0.00836788 | -0.007674 | 9.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_140_P_105_35_30 | -0.02666312 | -0.022615 | 17.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_140_P_105_35_40 | -0.02026489 | -0.017619 | 15.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_140_P_105_35_50 | -0.01634917 | -0.014458 | 13.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_140_P_105_35_60 | -0.01371430 | -0.012271 | 11.8% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_140_P_105_35_70 | -0.01181773 | -0.010667 | 10.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_140_P_105_35_80 | -0.01038643 | -0.009440 | 10.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_140_P_105_35_100 | -0.00836778 | -0.007668 | 9.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_152_P_133_19_30 | -0.02659824 | -0.022574 | 17.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_152_P_133_19_40 | -0.02025275 | -0.017595 | 15.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_152_P_133_19_50 | -0.01634816 | -0.014437 | 13.2% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_152_P_133_19_60 | -0.01371351 | -0.012253 | 11.9% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_152_P_133_19_70 | -0.01181710 | -0.010652 | 10.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_152_P_133_19_80 | -0.01038591 | -0.009377 | 10.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_169_P_169_0_30 | -0.02646036 | -0.022453 | 17.8% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_169_P_169_0_40 | -0.02020708 | -0.017520 | 15.3% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_169_P_169_0_50 | -0.01633933 | -0.014435 | 13.2% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_169_P_169_0_60 | -0.01371260 | -0.012208 | 12.3% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_169_P_169_0_70 | -0.01181636 | -0.010655 | 10.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_169_P_169_0_80 | -0.01038530 | -0.009430 | 10.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_178_P_89_89_40 | -0.02026116 | -0.017630 | 14.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_178_P_89_89_50 | -0.01634644 | -0.014461 | 13.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_178_P_89_89_60 | -0.01371218 | -0.012272 | 11.7% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_178_P_89_89_70 | -0.01181603 | -0.010667 | 10.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_178_P_89_89_80 | -0.01038502 | -0.009438 | 10.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_178_P_89_89_100 | -0.00836675 | -0.007666 | 9.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_181_P_181_0_30 | -0.02645247 | -0.022510 | 17.5% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_181_P_181_0_40 | -0.02020371 | -0.017569 | 15.0% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_181_P_181_0_50 | -0.01633787 | -0.014425 | 13.3% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_181_P_181_0_60 | -0.01371205 | -0.012248 | 12.0% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_181_P_181_0_70 | -0.01181592 | -0.010650 | 11.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_181_P_181_0_80 | -0.01038493 | -0.009426 | 10.2% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_181_P_181_0_100 | -0.00836669 | -0.007672 | 9.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_184_P_115_69_30 | -0.02669635 | -0.022661 | 17.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_184_P_115_69_40 | -0.02026072 | -0.017638 | 14.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_184_P_115_69_50 | -0.01634611 | -0.014464 | 13.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_184_P_115_69_60 | -0.01371193 | -0.012274 | 11.7% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_184_P_115_69_70 | -0.01181582 | -0.010669 | 10.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_184_P_115_69_80 | -0.01038485 | -0.009440 | 10.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_184_P_161_23_30 | -0.02659706 | -0.022576 | 17.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_184_P_161_23_40 | -0.02025082 | -0.017595 | 15.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_184_P_161_23_50 | -0.01634611 | -0.014436 | 13.2% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_184_P_161_23_60 | -0.01371193 | -0.012188 | 12.5% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_184_P_161_23_70 | -0.01181582 | -0.010651 | 10.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_184_P_161_23_80 | -0.01038485 | -0.009425 | 10.2% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_188_P_141_47_30 | -0.02666319 | -0.022624 | 17.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_188_P_141_47_40 | -0.02026043 | -0.017621 | 15.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_188_P_141_47_50 | -0.01634590 | -0.014457 | 13.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_188_P_141_47_60 | -0.01371177 | -0.012272 | 11.7% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_188_P_141_47_70 | -0.01181569 | -0.010667 | 10.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_188_P_141_47_80 | -0.01038475 | -0.009439 | 10.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_188_P_141_47_100 | -0.00836655 | -0.007668 | 9.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_216_P_189_27_30 | -0.02658911 | -0.022553 | 17.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_216_P_189_27_40 | -0.02024746 | -0.017580 | 15.2% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_216_P_189_27_50 | -0.01634466 | -0.014427 | 13.3% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_216_P_189_27_60 | -0.01371081 | -0.012245 | 12.0% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_216_P_189_27_70 | -0.01181492 | -0.010646 | 11.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_216_P_189_27_80 | -0.01038411 | -0.009371 | 10.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_226_P_113_113_40 | -0.02025825 | -0.017609 | 15.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_226_P_113_113_50 | -0.01634430 | -0.014461 | 13.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_226_P_113_113_60 | -0.01371053 | -0.012272 | 11.7% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_226_P_113_113_70 | -0.01181470 | -0.010666 | 10.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_226_P_113_113_80 | -0.01038392 | -0.009438 | 10.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_226_P_113_113_100 | -0.00836595 | -0.007665 | 9.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_229_P_229_0_30 | -0.02643613 | -0.022460 | 17.7% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_229_P_229_0_40 | -0.02019638 | -0.017538 | 15.2% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_229_P_229_0_50 | -0.01633436 | -0.014404 | 13.4% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_229_P_229_0_60 | -0.01371045 | -0.012233 | 12.1% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_229_P_229_0_70 | -0.01181463 | -0.010638 | 11.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_229_P_229_0_80 | -0.01038387 | -0.009416 | 10.3% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_229_P_229_0_100 | -0.00836591 | -0.007665 | 9.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_232_P_145_87_30 | -0.02669076 | -0.022642 | 17.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_232_P_145_87_40 | -0.02025797 | -0.017626 | 14.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_232_P_145_87_50 | -0.01634409 | -0.014459 | 13.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_232_P_145_87_60 | -0.01371037 | -0.012270 | 11.7% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_232_P_145_87_70 | -0.01181457 | -0.010664 | 10.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_232_P_145_87_80 | -0.01038382 | -0.009437 | 10.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_244_P_183_61_30 | -0.02666136 | -0.022617 | 17.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_244_P_183_61_40 | -0.02025745 | -0.017617 | 15.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_244_P_183_61_50 | -0.01634371 | -0.014434 | 13.2% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_244_P_183_61_60 | -0.01371008 | -0.012266 | 11.8% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_244_P_183_61_70 | -0.01181433 | -0.010662 | 10.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_244_P_183_61_80 | -0.01038362 | -0.009436 | 10.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_244_P_183_61_100 | -0.00836573 | -0.007640 | 9.5% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_274_P_137_137_30 | -0.02670247 | -0.022652 | 17.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_274_P_137_137_40 | -0.02025636 | -0.017630 | 14.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_274_P_137_137_50 | -0.01634291 | -0.014457 | 13.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_274_P_137_137_60 | -0.01370945 | -0.012268 | 11.8% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/fcc_274_P_137_137_70 | -0.01181383 | -0.010662 | 10.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/fcc_274_P_137_137_80 | -0.01038321 | -0.009435 | 10.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/rect-3x3x2_36_P_18_18_10 | -0.07102839 | -0.053740 | 32.2% | HEG-ZPF-STRICT-CHORD29 |
| HEG3D/rect-3x3x2_36_P_18_18_50 | -0.01638614 | -0.014498 | 13.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/rect-3x3x2_36_P_18_18_80 | -0.01040545 | -0.009456 | 10.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/rect-3x3x2_36_P_18_18_86.6 | -0.00963638 | -0.008790 | 9.6% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/rect-3x3x2_36_P_18_18_100 | -0.00838163 | -0.007693 | 9.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_7_P_7_0_50 | -0.01643857 | -0.014661 | 12.1% | HEG-ZPF-STRICT-CHORD29 |
| HEG3D/sc_7_P_7_0_100 | -0.00845888 | -0.007747 | 9.2% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_14_P_7_7_15 | -0.04971933 | -0.040928 | 21.5% | HEG-ZPF-STRICT-CHORD29 |
| HEG3D/sc_14_P_7_7_20 | -0.03866307 | -0.032491 | 19.0% | HEG-ZPF-STRICT-CHORD29 |
| HEG3D/sc_14_P_7_7_30 | -0.02669109 | -0.022978 | 16.2% | HEG-ZPF-STRICT-CHORD29 |
| HEG3D/sc_14_P_7_7_60 | -0.01380340 | -0.012382 | 11.5% | HEG3D-ZPF-STRICT-RS60 |
| HEG3D/sc_14_P_7_7_70 | -0.01188941 | -0.010749 | 10.6% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_14_P_7_7_80 | -0.01044570 | -0.009502 | 9.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_14_P_7_7_90 | -0.00931739 | -0.008522 | 9.3% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_14_P_7_7_100 | -0.00841093 | -0.007730 | 8.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_19_P_19_0_20 | -0.03763131 | -0.032011 | 17.6% | HEG-ZPF-STRICT-CHORD29 |
| HEG3D/sc_19_P_19_0_100 | -0.00839831 | -0.007719 | 8.8% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_27_P_27_0_30 | -0.02622835 | -0.022818 | 14.9% | HEG-ZPF-STRICT-CHORD29 |
| HEG3D/sc_27_P_27_0_70 | -0.01185106 | -0.010750 | 10.2% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_27_P_27_0_90 | -0.00929056 | -0.008532 | 8.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_54_P_27_27_10 | -0.06965258 | -0.054448 | 27.9% | HEG-ZPF-STRICT-CHORD29 |
| HEG3D/sc_54_P_27_27_15 | -0.04982260 | -0.040365 | 23.4% | HEG-ZPF-STRICT-CHORD29 |
| HEG3D/sc_54_P_27_27_20 | -0.03863728 | -0.032052 | 20.5% | HEG-ZPF-STRICT-CHORD29 |
| HEG3D/sc_54_P_27_27_50 | -0.01636955 | -0.014502 | 12.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_54_P_27_27_100 | -0.00837541 | -0.007692 | 8.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_66_P_33_33_20 | -0.03919462 | -0.031902 | 22.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_114_P_57_57_20 | -0.03913480 | -0.031799 | 23.1% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_128_P_64_64_110 | -0.00762897 | -0.007112 | 7.3% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_128_P_64_64_200 | -0.00426321 | -0.004062 | 5.0% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_162_P_81_81_20 | -0.03916885 | -0.031863 | 22.9% | HEG3D-ZPF-STRICT-TRANSFER141 |
| HEG3D/sc_246_P_123_123_20 | -0.03912259 | -0.031752 | 23.2% | HEG3D-ZPF-STRICT-TRANSFER141 |

### Electron gas in 2D (Ha per electron)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| HEG2D/square_21_P_21_0_40 | -0.02611260 | -0.024499 | 6.6% | HEG2D-ZPF-SELF-REFINE15 |
| HEG2D/square_21_P_21_0_75 | -0.01410880 | -0.013497 | 4.5% | HEG2D-ZPF-SELF-TRANSFER20 |
| HEG2D/square_26_P_13_13_5 | -0.18569965 | -0.150183 | 23.6% | HEG2D-ZPF-SQRT-CHORD10 |
| HEG2D/square_26_P_13_13_10 | -0.09934008 | -0.085753 | 15.8% | HEG2D-ZPF-SQRT-CHORD10 |
| HEG2D/square_26_P_13_13_20 | -0.05129260 | -0.046455 | 10.4% | HEG2D-ZPF-SQRT5 |
| HEG2D/square_26_P_13_13_30 | -0.03457490 | -0.032015 | 8.0% | HEG2D-ZPF-SELF-TRANSFER20 |
| HEG2D/square_26_P_13_13_50 | -0.02098700 | -0.019839 | 5.8% | HEG2D-ZPF-SELF-REFINE15 |
| HEG2D/square_37_P_37_0_20 | -0.05073752 | -0.046351 | 9.5% | HEG2D-ZPF-SELF-CHORD18 |
| HEG2D/square_37_P_37_0_40 | -0.02610980 | -0.024453 | 6.8% | HEG2D-ZPF-SELF-REFINE15 |
| HEG2D/square_37_P_37_0_75 | -0.01410880 | -0.013480 | 4.7% | HEG2D-ZPF-SELF-TRANSFER20 |
| HEG2D/square_42_P_21_21_5 | -0.18655714 | -0.150837 | 23.7% | HEG2D-ZPF-SQRT-CHORD10 |
| HEG2D/square_42_P_21_21_10 | -0.09948299 | -0.085783 | 16.0% | HEG2D-ZPF-SQRT-CHORD10 |
| HEG2D/square_42_P_21_21_20 | -0.05129260 | -0.046432 | 10.5% | HEG2D-ZPF-SQRT5 |
| HEG2D/square_42_P_21_21_30 | -0.03457490 | -0.031994 | 8.1% | HEG2D-ZPF-SELF-TRANSFER20 |
| HEG2D/square_42_P_21_21_50 | -0.02098700 | -0.019827 | 5.9% | HEG2D-ZPF-SELF-REFINE15 |
| HEG2D/square_57_P_57_0_10 | -0.09548450 | -0.084636 | 12.8% | HEG2D-ZPF-SELF-CHORD18 |
| HEG2D/square_57_P_57_0_20 | -0.05072475 | -0.046268 | 9.6% | HEG2D-ZPF-SELF-CHORD18 |
| HEG2D/square_57_P_57_0_40 | -0.02610800 | -0.024425 | 6.9% | HEG2D-ZPF-SELF-REFINE15 |
| HEG2D/square_57_P_57_0_75 | -0.01410880 | -0.013472 | 4.7% | HEG2D-ZPF-SELF-TRANSFER20 |
| HEG2D/square_58_P_29_29_5 | -0.18617103 | -0.149956 | 24.2% | HEG2D-ZPF-SQRT-CHORD10 |
| HEG2D/square_58_P_29_29_10 | -0.09941864 | -0.085583 | 16.2% | HEG2D-ZPF-SQRT-CHORD10 |
| HEG2D/square_58_P_29_29_20 | -0.05129260 | -0.046384 | 10.6% | HEG2D-ZPF-SQRT5 |
| HEG2D/square_58_P_29_29_30 | -0.03457490 | -0.031974 | 8.1% | HEG2D-ZPF-SELF-TRANSFER20 |
| HEG2D/square_58_P_29_29_50 | -0.02098700 | -0.019819 | 5.9% | HEG2D-ZPF-SELF-REFINE15 |
| HEG2D/square_69_P_69_0_10 | -0.09556639 | -0.084802 | 12.7% | HEG2D-ZPF-SELF-CHORD18 |
| HEG2D/square_69_P_69_0_20 | -0.05074067 | -0.046301 | 9.6% | HEG2D-ZPF-SELF-CHORD18 |
| HEG2D/square_69_P_69_0_40 | -0.02610970 | -0.024432 | 6.9% | HEG2D-ZPF-SELF-REFINE15 |
| HEG2D/square_69_P_69_0_75 | -0.01410880 | -0.013491 | 4.6% | HEG2D-ZPF-SELF-TRANSFER20 |
| HEG2D/square_74_P_37_37_5 | -0.18644980 | -0.150244 | 24.1% | HEG2D-ZPF-SQRT-CHORD10 |
| HEG2D/square_74_P_37_37_10 | -0.09946510 | -0.085618 | 16.2% | HEG2D-ZPF-SQRT-CHORD10 |
| HEG2D/square_74_P_37_37_20 | -0.05129260 | -0.046386 | 10.6% | HEG2D-ZPF-SQRT5 |
| HEG2D/square_74_P_37_37_30 | -0.03457490 | -0.031971 | 8.1% | HEG2D-ZPF-SELF-TRANSFER20 |
| HEG2D/square_74_P_37_37_50 | -0.02098700 | -0.019817 | 5.9% | HEG2D-ZPF-SELF-REFINE15 |
| HEG2D/square_90_P_45_45_30 | -0.03457490 | -0.031967 | 8.2% | HEG2D-ZPF-SELF-TRANSFER20 |
| HEG2D/square_113_P_113_0_10 | -0.09554350 | -0.084612 | 12.9% | HEG2D-ZPF-SELF-CHORD18 |
| HEG2D/square_113_P_113_0_20 | -0.05073525 | -0.046245 | 9.7% | HEG2D-ZPF-SELF-CHORD18 |
| HEG2D/square_113_P_113_0_40 | -0.02610850 | -0.024414 | 6.9% | HEG2D-ZPF-SELF-REFINE15 |
| HEG2D/square_113_P_113_0_75 | -0.01410880 | -0.013492 | 4.6% | HEG2D-ZPF-SELF-TRANSFER20 |
| HEG2D/square_114_P_57_57_5 | -0.18631373 | -0.149912 | 24.3% | HEG2D-ZPF-SQRT-CHORD10 |
| HEG2D/square_114_P_57_57_10 | -0.09944243 | -0.085535 | 16.3% | HEG2D-ZPF-SQRT-CHORD10 |
| HEG2D/square_114_P_57_57_20 | -0.05129260 | -0.046361 | 10.6% | HEG2D-ZPF-SQRT5 |
| HEG2D/square_114_P_57_57_30 | -0.03457490 | -0.031895 | 8.4% | HEG2D-ZPF-SELF-TRANSFER20 |
| HEG2D/square_114_P_57_57_50 | -0.02098700 | -0.019772 | 6.1% | HEG2D-ZPF-SELF-REFINE15 |
| HEG2D/triangular_16_P_16_0_30 | -0.03456410 | -0.032022 | 7.9% | HEG2D-ZPF-SELF-TRANSFER20 |
| HEG2D/triangular_91_P_91_0_30 | -0.03456300 | -0.031943 | 8.2% | HEG2D-ZPF-SELF-TRANSFER20 |
| HEG2D/triangular_91_P_91_0_40 | -0.02613030 | -0.024442 | 6.9% | HEG2D-ZPF-SELF-TRANSFER20 |
| HEG2D/triangular_169_P_169_0_30 | -0.03456230 | -0.031926 | 8.3% | HEG2D-ZPF-SELF-TRANSFER20 |
