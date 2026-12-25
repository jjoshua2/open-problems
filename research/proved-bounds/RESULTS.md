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

377 cells whose best registered floor comes from this folder (registry at commit `d71b29f5be` of `research-index`; 552 more cells have floors by others or by
methods kept elsewhere). The gap is the distance from the floor to the best energy we know, listed or ours; that energy is an upper value from sampling or
from a calculation, not proved here. `bounds.csv` has the same rows.

| system | cells | smallest gap | middle | largest | folders |
| --- | ---: | ---: | ---: | ---: | --- |
| Quantum dots | 7 | both sides proved, see above |  |  | `quantum-dot` |
| Atoms | 8 | both sides proved, see above |  |  | `atoms-sto3g` |
| Holstein rings | 18 | both sides proved, see above |  |  | `holstein` |
| Heisenberg magnets | 66 | 1.0% | 2.3% | 11.3% | `entropy`, `open-squares`, `squares-wide` |
| J1-J2 magnets | 90 | 0.031% | 1.7% | 10.8% | `chains`, `entropy`, `magnets`, `open-squares`, `square-range`, `squares-wide`, `squares` |
| Shastry-Sutherland magnets | 9 | 2.0% | 2.1% | 4.2% | `entropy`, `magnets` |
| Hubbard model | 158 | 1.8% | 16.6% | 31.5% | `entropy-fermions`, `fermions` |
| t-J model | 13 | 6.5% | 12.6% | 15.9% | `entropy-fermions` |
| Bose-Hubbard model | 8 | 0.48% | 2.6% | 4.5% | `bose-hubbard` |

### Heisenberg magnets (S.S per site)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| Heisenberg/honeycomb-7x7_98_P | -0.55393600 | -0.545967 | 1.5% | ENT `honeycomb14b` |
| Heisenberg/kagome-2r3x2r3-4x4_576_P | -0.44597600 | -0.428720 | 4.0% | ENT16K |
| Heisenberg/kagome-8x8_192_P | -0.44597600 | -0.436252 | 2.2% | ENT16K |
| Heisenberg/kagome-10x10_300_P | -0.44597600 | -0.435947 | 2.3% | ENT16K |
| Heisenberg/kagome-12x12_432_P | -0.44597600 | -0.435813 | 2.3% | ENT16K |
| Heisenberg/kagome-14x14_588_P | -0.44597600 | -0.435749 | 2.3% | ENT16K |
| Heisenberg/kagome-16x16_768_P | -0.44597600 | -0.435210 | 2.5% | ENT16K |
| Heisenberg/kagome-18x18_972_P | -0.44597600 | -0.432180 | 3.2% | ENT16K |
| Heisenberg/kagome-20x20_1200_P | -0.44597600 | -0.428718 | 4.0% | ENT16K |
| Heisenberg/kagome-24x24_1728_P | -0.44597600 | -0.428725 | 4.0% | ENT16K |
| Heisenberg/kagome-28x28_2352_P | -0.44597600 | -0.428711 | 4.0% | ENT16K |
| Heisenberg/pyrochlore-2x2x2_128_P | -0.54294130 | -0.492643 | 10.2% | ENT `pyrochlore13` |
| Heisenberg/pyrochlore-3x3x3_432_P | -0.54294130 | -0.488770 | 11.1% | ENT `pyrochlore13` |
| Heisenberg/pyrochlore-4x4x4_1024_P | -0.54294130 | -0.488002 | 11.3% | ENT `pyrochlore13` |
| Heisenberg/shuriken_96_P | -0.44937780 | -0.439982 | 2.1% | ENT `shuriken14` |
| Heisenberg/shuriken_216_P | -0.44937780 | -0.439491 | 2.2% | ENT `shuriken14` |
| Heisenberg/shuriken_384_P | -0.44937780 | -0.438990 | 2.4% | ENT `shuriken14` |
| Heisenberg/square_36_O | -0.60861700 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_64_O | -0.62549060 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_64_P | -0.67649014 | none |  | SOS-W `square8_0-1` |
| Heisenberg/square_100_O | -0.63552760 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_100_P | -0.67502280 | none |  | SOS-W `square10_0-1` |
| Heisenberg/square_144_O | -0.64218270 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_144_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_196_O | -0.64691860 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_196_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_256_O | -0.65046080 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_256_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_324_O | -0.65321010 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_324_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_400_O | -0.65540590 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_400_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_484_O | -0.65720000 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_484_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_576_O | -0.65869350 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_576_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_676_O | -0.65995600 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_676_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_784_O | -0.66103740 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_784_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_900_O | -0.66197390 | -0.655241 | 1.0% | RPC, interior from SOS-W |
| Heisenberg/square_900_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_1024_O | -0.66279280 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_1024_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_1296_O | -0.66415680 | -0.657523 | 1.0% | RPC, interior from SOS-W |
| Heisenberg/square_1296_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_1600_O | -0.66524700 | -0.658657 | 1.0% | RPC, interior from SOS-W |
| Heisenberg/square_1600_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_1936_O | -0.66613840 | -0.659565 | 1.0% | RPC, interior from SOS-W |
| Heisenberg/square_1936_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_2116_O | -0.66652580 | -0.659941 | 1.0% | RPC, interior from SOS-W |
| Heisenberg/square_2304_O | -0.66688080 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_2304_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_2500_O | -0.66720740 | -0.660649 | 1.0% | RPC, interior from SOS-W |
| Heisenberg/square_2704_O | -0.66750880 | -0.660967 | 1.0% | RPC, interior from SOS-W |
| Heisenberg/square_2704_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_3136_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_3600_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_4096_O | -0.66892060 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_4096_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_5184_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_6400_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_7744_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_9216_O | -0.67095750 | none |  | RPC, interior from SOS-W |
| Heisenberg/square_9216_P | -0.67502280 | none |  | RPC, SOS-W `square10_0-1` |
| Heisenberg/square_16384_O | -0.67197490 | none |  | RPC, interior from SOS-W |

### J1-J2 magnets (S.S per site)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| J1J2/chain_100_P_0.1 | -0.42617290 | -0.425417 | 0.18% | CG |
| J1J2/chain_100_P_0.2 | -0.40912863 | -0.408573 | 0.14% | CG |
| J1J2/chain_100_P_0.3 | -0.39364312 | -0.393127 | 0.13% | CG |
| J1J2/chain_100_P_0.4 | -0.38089832 | -0.380388 | 0.13% | CG |
| J1J2/chain_100_P_0.6 | -0.38092268 | -0.380804 | 0.031% | CG |
| J1J2/honeycomb-7x7_98_P_0.2 | -0.45966260 | -0.453800 | 1.3% | ENT `honeycomb14_J2` |
| J1J2/rectangular-8x16_128_PO_0.5 | -0.50348540 | -0.495544 | 1.6% | RPC, interior from SOS-W |
| J1J2/square_64_O_0.2 | -0.56543630 | -0.559387 | 1.1% | RPC, interior from SOS-W |
| J1J2/square_64_O_0.5 | -0.49117020 | -0.483837 | 1.5% | RPC, interior from SOS-W |
| J1J2/square_64_O_0.8 | -0.52764320 | -0.505461 | 4.4% | SOS-O |
| J1J2/square_64_P_0.1 | -0.63594796 | -0.633093 | 0.45% | SOS-W `square8_1-10` |
| J1J2/square_64_P_0.2 | -0.59796854 | -0.594508 | 0.58% | SOS-W `square8_1-5` |
| J1J2/square_64_P_0.3 | -0.56259276 | -0.558295 | 0.77% | SOS-W `square8_3-10` |
| J1J2/square_64_P_0.4 | -0.53095525 | -0.525653 | 1.0% | SOS-W `square8_2-5` |
| J1J2/square_64_P_0.5 | -0.50636741 | -0.498963 | 1.5% | SOS-W `square8_1-2` |
| J1J2/square_64_P_0.6 | -0.52631100 | -0.481606 | 9.3% | MAG `j3-5_4x4_r5` |
| J1J2/square_64_P_0.7 | -0.53386144 | -0.522091 | 2.3% | SOS-W `square8_7-10` |
| J1J2/square_64_P_0.8 | -0.58993710 | -0.577310 | 2.2% | SOS `square8_4-5` |
| J1J2/square_64_P_0.9 | -0.65127141 | -0.637518 | 2.2% | SOS `square8_9-10` |
| J1J2/square_64_P_0.45 | -0.51745274 | -0.511331 | 1.2% | SOS-W `square8_9-20` |
| J1J2/square_64_P_0.48 | -0.51059136 | -0.503485 | 1.4% | SOS-W `square8_12-25` |
| J1J2/square_64_P_0.52 | -0.50291907 | -0.494370 | 1.7% | SOS-W `square8_13-25` |
| J1J2/square_64_P_0.55 | -0.49901844 | -0.488820 | 2.1% | SOS-W `square8_11-20` |
| J1J2/square_64_P_0.65 | -0.51115999 | -0.498312 | 2.6% | SOS-W `square8_13-20` |
| J1J2/square_64_P_1 | -0.71509667 | -0.700508 | 2.1% | SOS `square8_1-1` |
| J1J2/square_100_O_0.2 | -0.57221760 | -0.565353 | 1.2% | RPC, interior from SOS-W |
| J1J2/square_100_O_0.3 | -0.54368910 | -0.536188 | 1.4% | RPC, interior from SOS-W |
| J1J2/square_100_O_0.4 | -0.51656810 | -0.509450 | 1.4% | RPC, interior from SOS-W |
| J1J2/square_100_O_0.5 | -0.49470410 | -0.486178 | 1.8% | RPC, interior from SOS-W |
| J1J2/square_100_O_0.6 | -0.49768760 | -0.467855 | 6.4% | SOS-O line in J2, interior from SOS-W |
| J1J2/square_100_O_0.7 | -0.50067110 | -0.475003 | 5.4% | SOS-O |
| J1J2/square_100_O_0.8 | -0.54344630 | -0.517837 | 4.9% | SOS-O |
| J1J2/square_100_P_0.1 | -0.63586240 | -0.631365 | 0.71% | SOS `square10_1-10` |
| J1J2/square_100_P_0.2 | -0.59796854 | -0.592982 | 0.84% | RPC, SOS-W `square8_1-5` |
| J1J2/square_100_P_0.3 | -0.56259276 | -0.556912 | 1.0% | RPC, SOS-W `square8_3-10` |
| J1J2/square_100_P_0.4 | -0.53066439 | -0.524361 | 1.2% | SOS-W `square10_2-5` |
| J1J2/square_100_P_0.5 | -0.50590461 | -0.497694 | 1.6% | SOS-W `square10_1-2` |
| J1J2/square_100_P_0.6 | -0.49698546 | -0.478390 | 3.9% | SOS-W `square10_3-5` |
| J1J2/square_100_P_0.7 | -0.53206644 | -0.519035 | 2.5% | SOS-W `square10_7-10` |
| J1J2/square_100_P_0.8 | -0.58744463 | -0.574130 | 2.3% | SOS `square10_4-5` |
| J1J2/square_100_P_0.9 | -0.64824948 | -0.634170 | 2.2% | SOS `square10_9-10` |
| J1J2/square_100_P_0.44 | -0.51983486 | -0.512730 | 1.4% | SOS-W line in J2, `square10_2-5` and `square10_9-20` |
| J1J2/square_100_P_0.45 | -0.51712747 | -0.510010 | 1.4% | SOS-W `square10_9-20` |
| J1J2/square_100_P_0.46 | -0.51488290 | -0.507440 | 1.5% | SOS-W line in J2, `square10_9-20` and `square10_1-2` |
| J1J2/square_100_P_0.48 | -0.51039376 | -0.502310 | 1.6% | SOS-W line in J2, `square10_9-20` and `square10_1-2` |
| J1J2/square_100_P_0.55 | -0.49846736 | -0.486930 | 2.4% | SOS-W `square10_11-20` |
| J1J2/square_100_P_0.65 | -0.51018052 | -0.494672 | 3.1% | SOS `square10_13-20` |
| J1J2/square_100_P_1 | -0.71157021 | -0.696700 | 2.1% | SOS `square10_1-1` |
| J1J2/square_100_P_1.2 | -0.84202849 | -0.825650 | 2.0% | SOS `square10_6-5` |
| J1J2/square_100_P_1.5 | -1.04200221 | -1.023710 | 1.8% | SOS `square10_3-2` |
| J1J2/square_144_O_0.2 | -0.57666220 | -0.568615 | 1.4% | RPC, interior from SOS-W |
| J1J2/square_144_O_0.3 | -0.54710400 | -0.538843 | 1.5% | RPC, interior from SOS-W |
| J1J2/square_144_O_0.4 | -0.51919350 | -0.511092 | 1.6% | RPC, interior from SOS-W |
| J1J2/square_144_O_0.5 | -0.49689700 | -0.486715 | 2.1% | RPC, interior from SOS-W |
| J1J2/square_144_O_0.6 | -0.50492910 | -0.467958 | 7.9% | SOS-O line in J2, interior from SOS-W |
| J1J2/square_144_O_0.7 | -0.51296120 | -0.479893 | 6.9% | SOS-O |
| J1J2/square_144_O_0.8 | -0.58046350 | -0.523733 | 10.8% | SOS-O at J2 = 0.7 plus diagonal bonds, interior from SOS-W |
| J1J2/square_144_P_0.5 | -0.50590461 | -0.496989 | 1.8% | RPC, SOS-W `square10_1-2` |
| J1J2/square_144_P_0.6 | -0.49805990 | -0.477150 | 4.4% | SOS `square12_3-5` |
| J1J2/square_144_P_0.44 | -0.51983486 | -0.512250 | 1.5% | RPC with SOS-W line in J2, `square10_2-5` and `square10_9-20` |
| J1J2/square_144_P_0.45 | -0.51712747 | -0.509560 | 1.5% | RPC, SOS-W `square10_9-20` |
| J1J2/square_144_P_0.46 | -0.51488290 | -0.506970 | 1.6% | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` |
| J1J2/square_144_P_0.48 | -0.51039376 | -0.501830 | 1.7% | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` |
| J1J2/square_144_P_0.52 | -0.50354640 | -0.492398 | 2.3% | RPC with SOS-W line in J2, `square10_1-2` and SOS `square12_11-20` |
| J1J2/square_144_P_0.55 | -0.50000907 | -0.486410 | 2.8% | SOS `square12_11-20` |
| J1J2/square_196_P_0.4 | -0.53066439 | -0.523180 | 1.4% | RPC, SOS-W `square10_2-5` |
| J1J2/square_196_P_0.5 | -0.50590461 | -0.496740 | 1.8% | RPC, SOS-W `square10_1-2` |
| J1J2/square_196_P_0.6 | -0.50915750 | -0.476780 | 6.8% | SOS-R `J2_3-5` |
| J1J2/square_196_P_0.44 | -0.51983486 | -0.512000 | 1.5% | RPC with SOS-W line in J2, `square10_2-5` and `square10_9-20` |
| J1J2/square_196_P_0.45 | -0.51712747 | -0.509300 | 1.5% | RPC, SOS-W `square10_9-20` |
| J1J2/square_196_P_0.46 | -0.51488290 | -0.506750 | 1.6% | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` |
| J1J2/square_196_P_0.48 | -0.51039376 | -0.501590 | 1.8% | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` |
| J1J2/square_196_P_0.55 | -0.50395040 | -0.486050 | 3.7% | SOS-R `J2_11-20` |
| J1J2/square_256_P_0.5 | -0.50590461 | -0.496914 | 1.8% | RPC, SOS-W `square10_1-2` |
| J1J2/square_256_P_0.6 | -0.50915750 | -0.476560 | 6.8% | SOS-R `J2_3-5` |
| J1J2/square_256_P_0.44 | -0.51983486 | -0.511880 | 1.6% | RPC with SOS-W line in J2, `square10_2-5` and `square10_9-20` |
| J1J2/square_256_P_0.45 | -0.51712747 | -0.509230 | 1.6% | RPC, SOS-W `square10_9-20` |
| J1J2/square_256_P_0.46 | -0.51488290 | -0.506620 | 1.6% | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` |
| J1J2/square_256_P_0.48 | -0.51039376 | -0.501470 | 1.8% | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` |
| J1J2/square_256_P_0.52 | -0.50512293 | -0.492230 | 2.6% | RPC with SOS-W line in J2, `square10_1-2` and SOS-R `J2_11-20` |
| J1J2/square_256_P_0.55 | -0.50395040 | -0.486020 | 3.7% | SOS-R `J2_11-20` |
| J1J2/square_324_P_0.4 | -0.53066439 | -0.522900 | 1.5% | RPC, SOS-W `square10_2-5` |
| J1J2/square_324_P_0.5 | -0.50590461 | -0.496590 | 1.9% | RPC, SOS-W `square10_1-2` |
| J1J2/square_324_P_0.6 | -0.50915750 | -0.476520 | 6.8% | SOS-R `J2_3-5` |
| J1J2/square_324_P_0.44 | -0.51983486 | -0.511790 | 1.6% | RPC with SOS-W line in J2, `square10_2-5` and `square10_9-20` |
| J1J2/square_324_P_0.45 | -0.51712747 | -0.509060 | 1.6% | RPC, SOS-W `square10_9-20` |
| J1J2/square_324_P_0.46 | -0.51488290 | -0.506510 | 1.7% | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` |
| J1J2/square_324_P_0.48 | -0.51039376 | -0.501390 | 1.8% | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` |
| J1J2/square_324_P_0.55 | -0.50395040 | -0.485890 | 3.7% | SOS-R `J2_11-20` |
| J1J2/square_400_P_0.5 | -0.50590461 | -0.496799 | 1.8% | RPC, SOS-W `square10_1-2` |

### Shastry-Sutherland magnets (S.S per site)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| ShastrySutherland/square_64_P_J0.8_Jd1 | -0.46679400 | -0.449829 | 3.8% | MAG `ss8_4x4_00_r5` |
| ShastrySutherland/square_100_P_J0.8_Jd1 | -0.45847770 | -0.449342 | 2.0% | ENT `shastry8_15` |
| ShastrySutherland/square_144_P_J0.7_Jd1 | -0.39956580 | -0.383594 | 4.2% | ENT `shastry7_15` |
| ShastrySutherland/square_144_P_J0.8_Jd1 | -0.45847770 | -0.449078 | 2.1% | ENT `shastry8_15` |
| ShastrySutherland/square_196_P_J0.8_Jd1 | -0.45847770 | -0.448929 | 2.1% | ENT `shastry8_15` |
| ShastrySutherland/square_256_P_J0.7_Jd1 | -0.39956580 | -0.386080 | 3.5% | ENT `shastry7_15` |
| ShastrySutherland/square_256_P_J0.8_Jd1 | -0.45847770 | -0.448881 | 2.1% | ENT `shastry8_15` |
| ShastrySutherland/square_324_P_J0.8_Jd1 | -0.45847770 | -0.448859 | 2.1% | ENT `shastry8_15` |
| ShastrySutherland/square_400_O_J0.8_Jd1 | -0.45847770 | -0.442928 | 3.5% | ENT `shastry8_15`, open cell |

### Hubbard model (t per site)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| Hubbard/chain_24_O_10_8 | -0.58634800 | -0.563100 | 4.1% | FENT `chain_U8` |
| Hubbard/rectangular-4x8_32_PO_14_8 | -0.90829300 | -0.736391 | 23.3% | FSOS `box4_U8_n0875`, open cell on the 4x16 torus |
| Hubbard/rectangular-4x8_32_P_14_8 | -0.90829300 | -0.768337 | 18.2% | FSOS `box4_U8_n0875` |
| Hubbard/rectangular-4x12_48_P_21_8 | -0.90829300 | -0.766200 | 18.5% | FSOS `box4_U8_n0875` |
| Hubbard/rectangular-4x16_64_O_28_8 | -0.87390700 | -0.685370 | 27.5% | FENT `U8`, open cell |
| Hubbard/rectangular-4x16_64_PO_26_2 | -1.45576600 | -1.285266 | 13.3% | FSOS `box4_U8_n0875` + `free`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_PO_26_8 | -1.02368700 | -0.853368 | 20.0% | FSOS `box4_U8_n0875`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_PO_28_2 | -1.44458500 | -1.261187 | 14.5% | FSOS `box4_U8_n0875` + `free`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_PO_28_8 | -0.90829300 | -0.750833 | 21.0% | FSOS `box4_U8_n0875`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_PO_30_2 | -1.42370500 | -1.219906 | 16.7% | FSOS `box4_U8_n0875` + `free`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_PO_30_8 | -0.79290000 | -0.637875 | 24.3% | FSOS `box4_U8_n0875`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_PO_32_2 | -1.37633500 | -1.171078 | 17.5% | FSOS `box4_U8_n1` + `free`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_PO_32_8 | -0.60162000 | -0.514422 | 17.0% | FSOS `box4_U8_n1`, open cell on the 4x32 torus |
| Hubbard/rectangular-4x16_64_P_28_8 | -0.90829300 | -0.766455 | 18.5% | FSOS `box4_U8_n0875` |
| Hubbard/rectangular-4x24_96_P_40_4 | -1.29670700 | -1.083196 | 19.7% | FSOS `box4_U8_n0875` + `free` |
| Hubbard/rectangular-6x16_96_P_42_8 | -0.87390700 | -0.759349 | 15.1% | FENT `U8` |
| Hubbard/rectangular-6x32_192_P_84_8 | -0.87390700 | -0.758635 | 15.2% | FENT `U8` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.1 | -0.73780800 | -0.630167 | 17.1% | FENT `U12` + `U12_tm03` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.2 | -0.74782300 | -0.630562 | 18.6% | FENT `U12` + `U12_tm03` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.3 | -0.75783700 | -0.633551 | 19.6% | FENT `U12_tm03` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.4 | -0.79871700 | -0.638865 | 25.0% | FENT `U12_tm03` + sums of squares (FSOS) |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.5 | -0.83958700 | -0.645734 | 30.0% | FSOS `U12_tm05_n0875` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.35 | -0.77827700 | -0.635717 | 22.4% | FENT `U12_tm03` + sums of squares (FSOS) |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.45 | -0.81915700 | -0.641912 | 27.6% | FENT `U12_tm03` + sums of squares (FSOS) |
| Hubbard/rectangular-6x48_288_P_120_8 | -0.95644900 | -0.829884 | 15.3% | FENT `U8` |
| Hubbard/rectangular-6x48_288_P_126_8 | -0.87390700 | -0.758245 | 15.3% | FENT `U8` |
| Hubbard/rectangular-6x48_288_P_126_12 | -0.72779400 | -0.634464 | 14.7% | FENT `U12` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.1 | -0.73780800 | -0.626553 | 17.8% | FENT `U12` + `U12_tm03` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.2 | -0.74782300 | -0.627429 | 19.2% | FENT `U12` + `U12_tm03` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.3 | -0.75783700 | -0.630879 | 20.1% | FENT `U12_tm03` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.4 | -0.79871700 | -0.638100 | 25.2% | FENT `U12_tm03` + sums of squares (FSOS) |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.5 | -0.83958700 | -0.646656 | 29.8% | FSOS `U12_tm05_n0875` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.35 | -0.77827700 | -0.634579 | 22.6% | FENT `U12_tm03` + sums of squares (FSOS) |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.45 | -0.81915700 | -0.642604 | 27.5% | FENT `U12_tm03` + sums of squares (FSOS) |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.1 | -0.75823800 | -0.646221 | 17.3% | FENT `U12` + `U12_tp025_7` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.2 | -0.78868300 | -0.662622 | 19.0% | FENT `U12` + `U12_tp025_7` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.05 | -0.74301600 | -0.639967 | 16.1% | FENT `U12` + `U12_tp025_7` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.15 | -0.77346100 | -0.652986 | 18.4% | FENT `U12` + `U12_tp025_7` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.25 | -0.80390500 | -0.673400 | 19.4% | FENT `U12_tp025_7` |
| Hubbard/rectangular-6x48_288_P_132_8 | -0.79136600 | -0.682908 | 15.9% | FENT `U8` |
| Hubbard/rectangular-6x64_384_P_168_8 | -0.87390700 | -0.754192 | 15.9% | FENT `U8` |
| Hubbard/rectangular-8x10_80_P_35_8_t12_-0.2 | -0.86681800 | -0.742700 | 16.7% | FENT `U8_tm02` |
| Hubbard/rectangular-8x12_96_P_42_8_t12_-0.2 | -0.86681800 | -0.745600 | 16.3% | FENT `U8_tm02` |
| Hubbard/rectangular-8x16_128_O_56_8 | -0.87390700 | -0.713090 | 22.6% | FENT `U8`, open cell |
| Hubbard/rectangular-8x16_128_O_60_8 | -0.75009500 | -0.601880 | 24.6% | FENT `U8`, open cell |
| Hubbard/rectangular-8x16_128_P_56_8 | -0.87390700 | -0.759058 | 15.1% | FENT `U8` |
| Hubbard/rectangular-8x16_128_P_56_8_t12_-0.2 | -0.86681800 | -0.743581 | 16.6% | FENT `U8_tm02` |
| Hubbard/rectangular-8x18_144_P_63_8_t12_-0.2 | -0.86681800 | -0.742100 | 16.8% | FENT `U8_tm02` |
| Hubbard/rectangular-8x20_160_P_70_8_t12_-0.2 | -0.86681800 | -0.743300 | 16.6% | FENT `U8_tm02` |
| Hubbard/rectangular-8x24_192_P_84_8 | -0.87390700 | -0.757417 | 15.4% | FENT `U8` |
| Hubbard/rectangular-8x24_192_P_84_8_t12_-0.2 | -0.86681800 | -0.743220 | 16.6% | FENT `U8_tm02` |
| Hubbard/rectangular-8x32_256_P_112_8 | -0.87390700 | -0.757675 | 15.3% | FENT `U8` |
| Hubbard/rectangular-8x32_256_P_112_8_t12_-0.2 | -0.86681800 | -0.742000 | 16.8% | FENT `U8_tm02` |
| Hubbard/rectangular-8x48_384_P_176_8 | -0.79136600 | -0.681048 | 16.2% | FENT `U8` |
| Hubbard/rectangular-10x16_160_O_70_8 | -0.87390700 | -0.716260 | 22.0% | FENT `U8`, open cell |
| Hubbard/rectangular-10x16_160_P_70_8_t12_-0.2 | -0.86681800 | -0.743400 | 16.6% | FENT `U8_tm02` |
| Hubbard/rectangular-12x16_192_O_84_8 | -0.87390700 | -0.722120 | 21.0% | FENT `U8`, open cell |
| Hubbard/rectangular-12x16_192_P_84_8 | -0.87390700 | -0.757670 | 15.3% | FENT `U8` |
| Hubbard/rectangular-12x16_192_P_84_8_t12_-0.2 | -0.86681800 | -0.744000 | 16.5% | FENT `U8_tm02` |
| Hubbard/rectangular-14x16_224_P_98_8 | -0.87390700 | -0.758299 | 15.2% | FENT `U8` |
| Hubbard/rectangular-16x32_512_P_224_8 | -0.87390700 | -0.754273 | 15.9% | FENT `U8` |
| Hubbard/rectangular-16x32_512_P_224_8_t12_-0.2 | -0.86681800 | -0.739288 | 17.3% | FENT `U8_tm02` |
| Hubbard/square_16_O_7_8 | -0.87390700 | none |  | FENT `U8`, open cell |
| Hubbard/square_16_O_8_8 | -0.57951300 | none |  | FENT `U8_n1`, open cell |
| Hubbard/square_16_PA_8_2 | -1.43073500 | none |  | FSOS `box4_U8_n1` + `free` |
| Hubbard/square_16_PA_8_4 | -1.15436300 | none |  | FSOS `box4_U8_n1` + `free` |
| Hubbard/square_16_PA_8_6 | -0.87799200 | none |  | FSOS `box4_U8_n1` + `free` |
| Hubbard/square_16_PA_8_8 | -0.60162000 | none |  | FSOS `box4_U8_n1` |
| Hubbard/square_16_P_5_8 | -1.36986800 | none |  | FSOS `box4_U8_n0875` |
| Hubbard/square_16_P_8_6 | -0.82621500 | none |  | FSOS `box4_U8_n1` + `free` |
| Hubbard/square_16_P_8_8 | -0.60162000 | none |  | FSOS `box4_U8_n1` |
| Hubbard/square_36_O_16_8 | -0.84639300 | -0.657306 | 28.8% | FENT `U8`, open cell |
| Hubbard/square_36_O_17_8 | -0.73633800 | -0.559900 | 31.5% | FENT `U8`, open cell |
| Hubbard/square_36_PA_18_2 | -1.28790300 | none |  | FSOS `U2_n1` |
| Hubbard/square_36_PA_18_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_36_PA_18_6 | -0.73423700 | none |  | FSOS `U6_n1` |
| Hubbard/square_36_PA_18_8 | -0.57951300 | none |  | FENT `U8_n1` |
| Hubbard/square_50_P_21_8 | -0.94324200 | -0.823276 | 14.6% | FENT `U8` |
| Hubbard/square_64_O_31_8 | -0.68818800 | -0.532260 | 29.3% | FENT `U8`, open cell |
| Hubbard/square_64_PA_32_2 | -1.28790300 | none |  | FSOS `U2_n1` |
| Hubbard/square_64_PA_32_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_64_PA_32_6 | -0.73423700 | none |  | FSOS `U6_n1` |
| Hubbard/square_64_PA_32_8 | -0.57951300 | none |  | FENT `U8_n1` |
| Hubbard/square_64_PO_32_8 | -0.57951300 | none |  | FENT `U8_n1`, open cell |
| Hubbard/square_64_P_14_4 | -1.19952500 | -1.071478 | 12.0% | FSOS `free` |
| Hubbard/square_64_P_22_4 | -1.36977500 | -1.185136 | 15.6% | FSOS `U4_n0875` |
| Hubbard/square_64_P_25_4 | -1.26526400 | -1.131100 | 11.9% | FSOS `U4_n0875` |
| Hubbard/square_64_P_28_8_t12_-0.2 | -0.86681800 | -0.750580 | 15.5% | FENT `U8_tm02` |
| Hubbard/square_100_PA_50_2 | -1.28790300 | none |  | FSOS `U2_n1` |
| Hubbard/square_100_PA_50_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_100_PA_50_6 | -0.73423700 | none |  | FSOS `U6_n1` |
| Hubbard/square_100_PA_50_8 | -0.57951300 | none |  | FENT `U8_n1` |
| Hubbard/square_144_PA_72_2 | -1.28790300 | none |  | FSOS `U2_n1` |
| Hubbard/square_144_PA_72_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_144_PA_72_6 | -0.73423700 | none |  | FSOS `U6_n1` |
| Hubbard/square_144_PA_72_8 | -0.57951300 | none |  | FENT `U8_n1` |
| Hubbard/square_144_P_58_4 | -1.23816900 | -1.107648 | 11.8% | FSOS `U4_n0875` |
| Hubbard/square_144_P_60_2 | -1.40330800 | -1.296682 | 8.2% | FSOS `U4_n0875` + `free` |
| Hubbard/square_144_P_60_4 | -1.20720300 | -1.077833 | 12.0% | FSOS `U4_n0875` |
| Hubbard/square_144_P_60_6 | -1.08183100 | -0.929155 | 16.4% | FENT `U8` + sums of squares (FSOS) |
| Hubbard/square_144_P_60_10 | -0.88979600 | -0.765174 | 16.3% | FENT `U12` + `U8` |
| Hubbard/square_144_P_60_15 | -0.78298700 | -0.668632 | 17.1% | FENT `U15_7` |
| Hubbard/square_144_P_63_-2 | -2.15944400 | none |  | FSOS `particle-hole U4_n1` + `free` |
| Hubbard/square_144_P_63_-8 | -4.08680200 | -4.015900 | 1.8% | FSOS `particle-hole U8_n1` |
| Hubbard/square_144_P_63_8 | -0.87390700 | -0.757472 | 15.4% | FENT `U8` |
| Hubbard/square_144_P_63_8_t12_-0.2 | -0.86681800 | -0.744250 | 16.5% | FENT `U8_tm02` |
| Hubbard/square_144_P_72_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_144_P_72_8 | -0.57951300 | none |  | FENT `U8_n1` |
| Hubbard/square_196_PA_98_2 | -1.29685700 | none |  | FSOS `U4_n1` + `free` |
| Hubbard/square_196_PA_98_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_196_PA_98_6 | -0.73423700 | none |  | FSOS `U6_n1` |
| Hubbard/square_196_PA_98_8 | -0.57951300 | none |  | FENT `U8_n1` |
| Hubbard/square_196_P_98_2 | -1.28678200 | none |  | FSOS `U4_n1` + `free` |
| Hubbard/square_196_P_98_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_196_P_98_6 | -0.73423700 | none |  | FSOS `U6_n1` |
| Hubbard/square_196_P_98_8 | -0.57951300 | none |  | FENT `U8_n1` |
| Hubbard/square_256_O_112_8 | -0.87390700 | -0.728000 | 20.0% | FENT `U8`, open cell |
| Hubbard/square_256_O_112_8_t12_-0.2 | -0.86681800 | -0.709700 | 22.1% | FENT `U8_tm02`, open cell |
| Hubbard/square_256_PA_107_8 | -0.95129000 | -0.823329 | 15.5% | FENT `U8` |
| Hubbard/square_256_PA_128_2 | -1.28790300 | none |  | FSOS `U2_n1` |
| Hubbard/square_256_PA_128_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_256_PA_128_6 | -0.73423700 | none |  | FSOS `U6_n1` |
| Hubbard/square_256_PA_128_8 | -0.57951300 | none |  | FENT `U8_n1` |
| Hubbard/square_256_P_106_8 | -0.96676700 | -0.837877 | 15.4% | FENT `U8` |
| Hubbard/square_256_P_108_8 | -0.93581300 | -0.811984 | 15.3% | FENT `U8` |
| Hubbard/square_256_P_109_8 | -0.92033700 | -0.798962 | 15.2% | FENT `U8` |
| Hubbard/square_256_P_110_8 | -0.90486000 | -0.785301 | 15.2% | FENT `U8` |
| Hubbard/square_256_P_111_8 | -0.88938400 | -0.771957 | 15.2% | FENT `U8` |
| Hubbard/square_256_P_112_-4 | -2.71575400 | none |  | FSOS `particle-hole U4_n1` |
| Hubbard/square_256_P_112_-8 | -4.08680200 | none |  | FSOS `particle-hole U8_n1` |
| Hubbard/square_256_P_112_4 | -1.16075400 | -1.029162 | 12.8% | FSOS `U4_n0875` |
| Hubbard/square_256_P_112_6 | -1.01733600 | -0.865923 | 17.5% | FENT `U8` + sums of squares (FSOS) |
| Hubbard/square_256_P_112_8 | -0.87390700 | -0.760115 | 15.0% | FENT `U8` |
| Hubbard/square_256_P_112_8_t12_-0.1 | -0.87036300 | -0.744006 | 17.0% | FENT `U8` + `U8_tm02` |
| Hubbard/square_256_P_112_8_t12_-0.2 | -0.86681800 | -0.746600 | 16.1% | FENT `U8_tm02` |
| Hubbard/square_256_P_112_8_t12_-0.3 | -0.89994300 | -0.743157 | 21.1% | FENT `U8_tm03_7` |
| Hubbard/square_256_P_113_8 | -0.85843100 | -0.744552 | 15.3% | FENT `U8` |
| Hubbard/square_256_P_114_4 | -1.14333600 | -1.008494 | 13.4% | FSOS `U4_n0875` |
| Hubbard/square_256_P_114_6 | -0.99315000 | -0.840579 | 18.2% | FENT `U8` + sums of squares (FSOS) |
| Hubbard/square_256_P_114_8 | -0.84295400 | -0.730384 | 15.4% | FENT `U8` |
| Hubbard/square_256_P_115_8 | -0.82747800 | -0.715837 | 15.6% | FENT `U8` |
| Hubbard/square_256_P_116_8 | -0.81200100 | -0.701353 | 15.8% | FENT `U8` |
| Hubbard/square_256_P_117_8 | -0.79652400 | -0.686780 | 16.0% | FENT `U8` |
| Hubbard/square_256_P_118_8 | -0.78104800 | -0.672148 | 16.2% | FENT `U8` |
| Hubbard/square_256_P_120_8 | -0.75009500 | -0.640529 | 17.1% | FENT `U8` |
| Hubbard/square_256_P_128_-4 | -2.96575400 | none |  | FSOS `particle-hole U4_n1` |
| Hubbard/square_256_P_128_-8 | -4.58680200 | none |  | FSOS `particle-hole U8_n1` |
| Hubbard/square_256_P_128_2 | -1.28831900 | none |  | FSOS `U4_n1` + `free` |
| Hubbard/square_256_P_128_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_256_P_128_6 | -0.73423700 | none |  | FSOS `U6_n1` |
| Hubbard/square_256_P_128_8 | -0.57951300 | none |  | FENT `U8_n1` |
| Hubbard/square_288_P_120_2 | -1.43971400 | -1.295630 | 11.1% | FENT `U8` + `free` |
| Hubbard/square_288_P_120_4 | -1.27862500 | -1.072560 | 19.2% | FENT `U8` + `free` |
| Hubbard/square_288_P_120_6 | -1.11753700 | -0.918590 | 21.7% | FENT `U8` + `free` |
| Hubbard/square_400_P_175_8_t12_-0.2 | -0.86681800 | -0.743820 | 16.5% | FENT `U8_tm02` |
| Hubbard/square_576_P_252_8_t12_-0.2 | -0.86681800 | -0.745850 | 16.2% | FENT `U8_tm02` |
| Hubbard/square_1024_P_448_8 | -0.87390700 | -0.758727 | 15.2% | FENT `U8` |
| Hubbard/square_1024_P_448_8_t12_-0.2 | -0.86681800 | -0.747600 | 15.9% | FENT `U8_tm02` |

### t-J model (t per site)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| tJ/rectangular-4x8_32_O_h4_J0.4 | -0.68657200 | -0.592291 | 15.9% | FENT `tj04`, open cell |
| tJ/rectangular-6x8_48_O_h6_J0.4 | -0.69345300 | -0.607527 | 14.1% | FENT `tj04`, open cell |
| tJ/rectangular-6x16_96_PO_h8_J0.35 | -0.59866000 | -0.547083 | 9.4% | FENT `tj035`, open cell |
| tJ/rectangular-8x10_80_O_h10_J0.4 | -0.69871100 | -0.617800 | 13.1% | FENT `tj04`, open cell |
| tJ/rectangular-8x12_96_O_h12_J0.4 | -0.69997100 | -0.621880 | 12.6% | FENT `tj04`, open cell |
| tJ/square_16_O_h2_J0.4 | -0.67754400 | none |  | FENT `tj04`, open cell |
| tJ/square_18_P_h2_J0.4 | -0.69808600 | none |  | FENT `tj04_box8` |
| tJ/square_26_P_h2_J0.4 | -0.63757000 | none |  | FENT `tj04_box8` |
| tJ/square_26_P_h4_J0.4 | -0.77373200 | none |  | FENT `tj04_box8` |
| tJ/square_64_O_h1_J0.333333 | -0.41955200 | -0.380099 | 10.4% | FENT `tj033`, open cell |
| tJ/square_64_O_h8_J0.4 | -0.69677500 | -0.612120 | 13.8% | FENT `tj04`, open cell |
| tJ/square_64_P_h8_J0.4 | -0.70879400 | -0.665542 | 6.5% | FENT `tj04` |
| tJ/square_144_O_h18_J0.4 | -0.70320500 | -0.630320 | 11.6% | FENT `tj04`, open cell |

### Bose-Hubbard model (J per site)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| BoseHubbard/square_64_P_b64_U8.5 | -1.56210800 | -1.544668 | 1.1% | BSOS `L8_U8.5` |
| BoseHubbard/square_64_P_b64_U16.8 | -0.55921700 | -0.547830 | 2.1% | BSOS `L8_U16.8` |
| BoseHubbard/square_64_P_b64_U17 | -0.54831900 | -0.538040 | 1.9% | BSOS `L8_U17` |
| BoseHubbard/square_100_P_b100_U16 | -0.60717800 | -0.589720 | 3.0% | BSOS `L10_U16` |
| BoseHubbard/square_100_P_b100_U20 | -0.43538300 | -0.433290 | 0.48% | BSOS `L10_U20` |
| BoseHubbard/square_144_P_b144_U16.8 | -0.55723700 | -0.543200 | 2.6% | BSOS `L12_U16.8` |
| BoseHubbard/square_256_P_b256_U16.8 | -0.56602600 | -0.541910 | 4.5% | BSOS `L16_U16.8` |
| BoseHubbard/square_400_P_b400_U16.8 | -0.56317400 | -0.541820 | 3.9% | BSOS `L20_U16.8` |
