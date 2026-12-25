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

632 cells whose best registered floor comes from this folder (registry at commit `a2ec82e7a7` of `research-index`; 545 more cells have floors by others or by
methods kept elsewhere). The gap is the distance from the floor to the best energy we know, listed or ours; that energy is an upper value from sampling or
from a calculation, not proved here. `bounds.csv` has the same rows.

| system | cells | smallest gap | middle | largest | folders |
| --- | ---: | ---: | ---: | ---: | --- |
| Quantum dots | 7 | both sides proved, see above |  |  | `quantum-dot` |
| Atoms | 8 | both sides proved, see above |  |  | `atoms-sto3g` |
| Holstein rings | 18 | both sides proved, see above |  |  | `holstein` |
| Heisenberg magnets | 63 | 1.0% | 2.2% | 4.0% | `entropy`, `open-squares`, `squares-wide` |
| J1-J2 magnets | 90 | 0.031% | 1.7% | 10.8% | `chains`, `entropy`, `magnets`, `open-squares`, `square-range`, `squares-wide`, `squares` |
| Shastry-Sutherland magnets | 9 | 2.0% | 2.1% | 4.2% | `entropy`, `magnets` |
| Hubbard model | 158 | 1.6% | 15.0% | 31.5% | `entropy-fermions`, `fermions-wide`, `fermions` |
| t-J model | 13 | 6.5% | 12.6% | 15.9% | `entropy-fermions` |
| Bose-Hubbard model | 8 | 0.48% | 2.6% | 4.5% | `bose-hubbard` |
| Transverse-field Ising model | 24 | 0.028% | 0.14% | 0.35% | `ising` |
| Electron gas in 3D | 173 | 5.0% | 11.5% | 24.3% | `dilute-gas` |
| Electron gas in 2D | 45 | 4.7% | 8.3% | 17.5% | `dilute-gas` |
| Hydrogen chains | 16 | 0.21% | 0.58% | 0.72% | `hydrogen-chains` |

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
| Hubbard/rectangular-4x16_64_O_28_8 | -0.86255700 | -0.685370 | 25.9% | FSOS-W `mid_U8_n0875`, open cell |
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
| Hubbard/rectangular-6x16_96_P_42_8 | -0.86255700 | -0.759349 | 13.6% | FSOS-W `mid_U8_n0875` |
| Hubbard/rectangular-6x32_192_P_84_8 | -0.86255700 | -0.758635 | 13.7% | FSOS-W `mid_U8_n0875` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.1 | -0.73780800 | -0.630167 | 17.1% | FENT `U12` + `U12_tm03` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.2 | -0.74782300 | -0.630562 | 18.6% | FENT `U12` + `U12_tm03` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.3 | -0.75783700 | -0.633551 | 19.6% | FENT `U12_tm03` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.4 | -0.78059600 | -0.638865 | 22.2% | FSOS-W `mid_U12_tm05_n0875` + FENT `U12_tm03` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.5 | -0.80335400 | -0.645734 | 24.4% | FSOS-W `mid_U12_tm05_n0875` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.35 | -0.76921600 | -0.635717 | 21.0% | FSOS-W `mid_U12_tm05_n0875` + FENT `U12_tm03` |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.45 | -0.79197500 | -0.641912 | 23.4% | FSOS-W `mid_U12_tm05_n0875` + FENT `U12_tm03` |
| Hubbard/rectangular-6x48_288_P_120_8 | -0.93756700 | -0.829884 | 13.0% | FSOS-W `mid_U8_n0875` |
| Hubbard/rectangular-6x48_288_P_126_8 | -0.86255700 | -0.758245 | 13.8% | FSOS-W `mid_U8_n0875` |
| Hubbard/rectangular-6x48_288_P_126_12 | -0.72779400 | -0.634464 | 14.7% | FENT `U12` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.1 | -0.73780800 | -0.626553 | 17.8% | FENT `U12` + `U12_tm03` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.2 | -0.74782300 | -0.627429 | 19.2% | FENT `U12` + `U12_tm03` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.3 | -0.75783700 | -0.630879 | 20.1% | FENT `U12_tm03` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.4 | -0.77962600 | -0.638100 | 22.2% | FSOS-W `mid_U12_tm05_n0875` + FENT `U12_tm03` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.5 | -0.80141600 | -0.646656 | 23.9% | FSOS-W `mid_U12_tm05_n0875` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.35 | -0.76873200 | -0.634579 | 21.1% | FSOS-W `mid_U12_tm05_n0875` + FENT `U12_tm03` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.45 | -0.79052100 | -0.642604 | 23.0% | FSOS-W `mid_U12_tm05_n0875` + FENT `U12_tm03` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.1 | -0.74949700 | -0.646221 | 16.0% | FSOS-W `mid_U12_tp025_n0875` + FENT `U12` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.2 | -0.77120000 | -0.662622 | 16.4% | FSOS-W `mid_U12_tp025_n0875` + FENT `U12` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.05 | -0.73864500 | -0.639967 | 15.4% | FSOS-W `mid_U12_tp025_n0875` + FENT `U12` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.15 | -0.76034900 | -0.652986 | 16.4% | FSOS-W `mid_U12_tp025_n0875` + FENT `U12` |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.25 | -0.78205200 | -0.673400 | 16.1% | FSOS-W `mid_U12_tp025_n0875` |
| Hubbard/rectangular-6x48_288_P_132_8 | -0.78754700 | -0.682908 | 15.3% | FSOS-W `mid_U8_n0875` |
| Hubbard/rectangular-6x64_384_P_168_8 | -0.86255700 | -0.754192 | 14.4% | FSOS-W `mid_U8_n0875` |
| Hubbard/rectangular-8x10_80_P_35_8_t12_-0.2 | -0.85214100 | -0.742700 | 14.7% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/rectangular-8x12_96_P_42_8_t12_-0.2 | -0.85214100 | -0.745600 | 14.3% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/rectangular-8x16_128_O_56_8 | -0.86255700 | -0.713090 | 21.0% | FSOS-W `mid_U8_n0875`, open cell |
| Hubbard/rectangular-8x16_128_O_60_8 | -0.75004200 | -0.601880 | 24.6% | FSOS-W `mid_U8_n0875`, open cell |
| Hubbard/rectangular-8x16_128_P_56_8 | -0.86255700 | -0.759058 | 13.6% | FSOS-W `mid_U8_n0875` |
| Hubbard/rectangular-8x16_128_P_56_8_t12_-0.2 | -0.85214100 | -0.743581 | 14.6% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/rectangular-8x18_144_P_63_8_t12_-0.2 | -0.85374900 | -0.742100 | 15.0% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/rectangular-8x20_160_P_70_8_t12_-0.2 | -0.85214100 | -0.743300 | 14.6% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/rectangular-8x24_192_P_84_8 | -0.86255700 | -0.757417 | 13.9% | FSOS-W `mid_U8_n0875` |
| Hubbard/rectangular-8x24_192_P_84_8_t12_-0.2 | -0.85214100 | -0.743220 | 14.7% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/rectangular-8x32_256_P_112_8 | -0.86255700 | -0.757675 | 13.8% | FSOS-W `mid_U8_n0875` |
| Hubbard/rectangular-8x32_256_P_112_8_t12_-0.2 | -0.85222800 | -0.742000 | 14.9% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/rectangular-8x48_384_P_176_8 | -0.78754700 | -0.681048 | 15.6% | FSOS-W `mid_U8_n0875` |
| Hubbard/rectangular-10x16_160_O_70_8 | -0.86255700 | -0.716260 | 20.4% | FSOS-W `mid_U8_n0875`, open cell |
| Hubbard/rectangular-10x16_160_P_70_8_t12_-0.2 | -0.85214100 | -0.743400 | 14.6% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/rectangular-12x16_192_O_84_8 | -0.86255700 | -0.722120 | 19.4% | FSOS-W `mid_U8_n0875`, open cell |
| Hubbard/rectangular-12x16_192_P_84_8 | -0.86255700 | -0.757670 | 13.8% | FSOS-W `mid_U8_n0875` |
| Hubbard/rectangular-12x16_192_P_84_8_t12_-0.2 | -0.85214100 | -0.744000 | 14.5% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/rectangular-14x16_224_P_98_8 | -0.86255700 | -0.758299 | 13.7% | FSOS-W `mid_U8_n0875` |
| Hubbard/rectangular-16x32_512_P_224_8 | -0.86255700 | -0.754273 | 14.4% | FSOS-W `mid_U8_n0875` |
| Hubbard/rectangular-16x32_512_P_224_8_t12_-0.2 | -0.85222800 | -0.739288 | 15.3% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/square_16_O_7_8 | -0.86255700 | none |  | FSOS-W `mid_U8_n0875`, open cell |
| Hubbard/square_16_O_8_8 | -0.57951300 | none |  | FENT `U8_n1`, open cell |
| Hubbard/square_16_PA_8_2 | -1.43073500 | none |  | FSOS `box4_U8_n1` + `free` |
| Hubbard/square_16_PA_8_4 | -1.15436300 | none |  | FSOS `box4_U8_n1` + `free` |
| Hubbard/square_16_PA_8_6 | -0.87799200 | none |  | FSOS `box4_U8_n1` + `free` |
| Hubbard/square_16_PA_8_8 | -0.60162000 | none |  | FSOS `box4_U8_n1` |
| Hubbard/square_16_P_5_8 | -1.36986800 | none |  | FSOS `box4_U8_n0875` |
| Hubbard/square_16_P_8_6 | -0.82621500 | none |  | FSOS `box4_U8_n1` + `free` |
| Hubbard/square_16_P_8_8 | -0.60162000 | none |  | FSOS `box4_U8_n1` |
| Hubbard/square_36_O_16_8 | -0.83755400 | -0.657306 | 27.4% | FSOS-W `mid_U8_n0875`, open cell |
| Hubbard/square_36_O_17_8 | -0.73633800 | -0.559900 | 31.5% | FENT `U8`, open cell |
| Hubbard/square_36_PA_18_2 | -1.28790300 | none |  | FSOS `U2_n1` |
| Hubbard/square_36_PA_18_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_36_PA_18_6 | -0.72749800 | none |  | FSOS-W `mid_U6_n1` |
| Hubbard/square_36_PA_18_8 | -0.57951300 | none |  | FENT `U8_n1` |
| Hubbard/square_50_P_21_8 | -0.92556500 | -0.823276 | 12.4% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_64_O_31_8 | -0.67799700 | -0.532260 | 27.4% | FSOS-W `mid_U8_n1`, open cell |
| Hubbard/square_64_PA_32_2 | -1.28790300 | none |  | FSOS `U2_n1` |
| Hubbard/square_64_PA_32_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_64_PA_32_6 | -0.72749800 | none |  | FSOS-W `mid_U6_n1` |
| Hubbard/square_64_PA_32_8 | -0.57578300 | none |  | FSOS-W `mid_U8_n1` |
| Hubbard/square_64_PO_32_8 | -0.57951300 | none |  | FENT `U8_n1`, open cell |
| Hubbard/square_64_P_14_4 | -1.19952500 | -1.071478 | 12.0% | FSOS `free` |
| Hubbard/square_64_P_22_4 | -1.36341100 | -1.185136 | 15.0% | FSOS-W `mid_U4_n0875` |
| Hubbard/square_64_P_25_4 | -1.26193500 | -1.131100 | 11.6% | FSOS-W `mid_U4_n0875` |
| Hubbard/square_64_P_28_8_t12_-0.2 | -0.85214100 | -0.750580 | 13.5% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/square_100_PA_50_2 | -1.28790300 | none |  | FSOS `U2_n1` |
| Hubbard/square_100_PA_50_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_100_PA_50_6 | -0.72749800 | none |  | FSOS-W `mid_U6_n1` |
| Hubbard/square_100_PA_50_8 | -0.57578300 | none |  | FSOS-W `mid_U8_n1` |
| Hubbard/square_144_PA_72_2 | -1.28790300 | none |  | FSOS `U2_n1` |
| Hubbard/square_144_PA_72_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_144_PA_72_6 | -0.72749800 | none |  | FSOS-W `mid_U6_n1` |
| Hubbard/square_144_PA_72_8 | -0.57951300 | none |  | FENT `U8_n1` |
| Hubbard/square_144_P_58_4 | -1.23562600 | -1.107648 | 11.6% | FSOS-W `mid_U4_n0875` |
| Hubbard/square_144_P_60_2 | -1.40248600 | -1.296682 | 8.2% | FSOS-W `mid_U4_n0875` + `free` |
| Hubbard/square_144_P_60_4 | -1.20555900 | -1.077833 | 11.9% | FSOS-W `mid_U4_n0875` |
| Hubbard/square_144_P_60_6 | -1.07156300 | -0.929155 | 15.3% | FSOS-W `mid_U4_n0875` + `mid_U8_n0875` |
| Hubbard/square_144_P_60_10 | -0.87312800 | -0.765174 | 14.1% | FSOS-W `mid_U10_n0875` |
| Hubbard/square_144_P_60_15 | -0.78298700 | -0.668632 | 17.1% | FENT `U15_7` |
| Hubbard/square_144_P_63_-2 | -2.15944400 | none |  | FSOS `particle-hole U4_n1` + `free` |
| Hubbard/square_144_P_63_-8 | -4.07960400 | -4.015900 | 1.6% | FSOS-W `mid_U8_n1`, particle-hole map |
| Hubbard/square_144_P_63_8 | -0.86255700 | -0.757472 | 13.9% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_144_P_63_8_t12_-0.2 | -0.85214100 | -0.744250 | 14.5% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/square_144_P_72_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_144_P_72_8 | -0.57951300 | none |  | FENT `U8_n1` |
| Hubbard/square_196_PA_98_2 | -1.29685700 | none |  | FSOS `U4_n1` + `free` |
| Hubbard/square_196_PA_98_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_196_PA_98_6 | -0.72749800 | none |  | FSOS-W `mid_U6_n1` |
| Hubbard/square_196_PA_98_8 | -0.57578300 | none |  | FSOS-W `mid_U8_n1` |
| Hubbard/square_196_P_98_2 | -1.28678200 | none |  | FSOS `U4_n1` + `free` |
| Hubbard/square_196_P_98_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_196_P_98_6 | -0.72749800 | none |  | FSOS-W `mid_U6_n1` |
| Hubbard/square_196_P_98_8 | -0.57578300 | none |  | FSOS-W `mid_U8_n1` |
| Hubbard/square_256_O_112_8 | -0.86255700 | -0.728000 | 18.5% | FSOS-W `mid_U8_n0875`, open cell |
| Hubbard/square_256_O_112_8_t12_-0.2 | -0.85222800 | -0.709700 | 20.1% | FSOS-W `mid_U8_tm02_n0875`, open cell |
| Hubbard/square_256_PA_107_8 | -0.93287900 | -0.823329 | 13.3% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_256_PA_128_2 | -1.28790300 | none |  | FSOS `U2_n1` |
| Hubbard/square_256_PA_128_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_256_PA_128_6 | -0.72749800 | none |  | FSOS-W `mid_U6_n1` |
| Hubbard/square_256_PA_128_8 | -0.57578300 | none |  | FSOS-W `mid_U8_n1` |
| Hubbard/square_256_P_106_8 | -0.94694300 | -0.837877 | 13.0% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_256_P_108_8 | -0.91881500 | -0.811984 | 13.2% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_256_P_109_8 | -0.90475000 | -0.798962 | 13.2% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_256_P_110_8 | -0.89068600 | -0.785301 | 13.4% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_256_P_111_8 | -0.87662200 | -0.771957 | 13.6% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_256_P_112_-4 | -2.71575400 | none |  | FSOS `particle-hole U4_n1` |
| Hubbard/square_256_P_112_-8 | -4.08279200 | none |  | FSOS-W `mid_U8_n1`, particle-hole map |
| Hubbard/square_256_P_112_4 | -1.16045900 | -1.029162 | 12.8% | FSOS-W `mid_U4_n0875` |
| Hubbard/square_256_P_112_6 | -1.01150800 | -0.865923 | 16.8% | FSOS-W `mid_U4_n0875` + `mid_U8_n0875` |
| Hubbard/square_256_P_112_8 | -0.86255700 | -0.760115 | 13.5% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_256_P_112_8_t12_-0.1 | -0.85734900 | -0.744006 | 15.2% | FSOS-W `mid_U8_n0875` + `mid_U8_tm02_n0875` |
| Hubbard/square_256_P_112_8_t12_-0.2 | -0.85214100 | -0.746600 | 14.1% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/square_256_P_112_8_t12_-0.3 | -0.85969300 | -0.743157 | 15.7% | FSOS-W `mid_U8_tm03_n0875` |
| Hubbard/square_256_P_113_8 | -0.84849300 | -0.744552 | 14.0% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_256_P_114_4 | -1.14333600 | -1.008494 | 13.4% | FSOS `U4_n0875` |
| Hubbard/square_256_P_114_6 | -0.98888200 | -0.840579 | 17.6% | FSOS-W `mid_U8_n0875` + FSOS `U4_n0875` |
| Hubbard/square_256_P_114_8 | -0.83442900 | -0.730384 | 14.2% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_256_P_115_8 | -0.82036400 | -0.715837 | 14.6% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_256_P_116_8 | -0.80630000 | -0.701353 | 15.0% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_256_P_117_8 | -0.79223500 | -0.686780 | 15.4% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_256_P_118_8 | -0.77817100 | -0.672148 | 15.8% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_256_P_120_8 | -0.75004200 | -0.640529 | 17.1% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_256_P_128_-4 | -2.96575400 | none |  | FSOS `particle-hole U4_n1` |
| Hubbard/square_256_P_128_-8 | -4.58279200 | none |  | FSOS-W `mid_U8_n1`, particle-hole map |
| Hubbard/square_256_P_128_2 | -1.28831900 | none |  | FSOS `U4_n1` + `free` |
| Hubbard/square_256_P_128_4 | -0.96575400 | none |  | FSOS `U4_n1` |
| Hubbard/square_256_P_128_6 | -0.72749800 | none |  | FSOS-W `mid_U6_n1` |
| Hubbard/square_256_P_128_8 | -0.57951300 | none |  | FENT `U8_n1` |
| Hubbard/square_288_P_120_2 | -1.40317600 | -1.295630 | 8.3% | FSOS-W `mid_U4_n0875` + `free` |
| Hubbard/square_288_P_120_4 | -1.20555900 | -1.072560 | 12.4% | FSOS-W `mid_U4_n0875` |
| Hubbard/square_288_P_120_6 | -1.07156300 | -0.918590 | 16.7% | FSOS-W `mid_U4_n0875` + `mid_U8_n0875` |
| Hubbard/square_400_P_175_8_t12_-0.2 | -0.85214100 | -0.743820 | 14.6% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/square_576_P_252_8_t12_-0.2 | -0.85214100 | -0.745850 | 14.3% | FSOS-W `mid_U8_tm02_n0875` |
| Hubbard/square_1024_P_448_8 | -0.86255700 | -0.758727 | 13.7% | FSOS-W `mid_U8_n0875` |
| Hubbard/square_1024_P_448_8_t12_-0.2 | -0.85222800 | -0.747600 | 14.0% | FSOS-W `mid_U8_tm02_n0875` |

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
| HEG3D/bcc_27_P_27_0_30 | -0.02645213 | -0.022541 | 17.4% | ZPF `rs70` |
| HEG3D/bcc_27_P_27_0_50 | -0.01637542 | -0.014478 | 13.1% | ZPF `rs70` |
| HEG3D/bcc_27_P_27_0_70 | -0.01185106 | -0.010693 | 10.8% | ZPF `rs70` |
| HEG3D/bcc_27_P_27_0_90 | -0.00929056 | -0.008496 | 9.4% | ZPF `rs90` |
| HEG3D/bcc_64_P_32_32_80 | -0.01039425 | -0.009422 | 10.3% | ZPF `rs80` |
| HEG3D/bcc_64_P_32_32_90 | -0.00927385 | -0.008462 | 9.6% | ZPF `rs90` |
| HEG3D/bcc_64_P_32_32_100 | -0.00837347 | -0.007679 | 9.0% | ZPF `rs100` |
| HEG3D/bcc_64_P_32_32_125 | -0.00674201 | -0.006239 | 8.1% | ZPF `rs125` |
| HEG3D/bcc_64_P_64_0_80 | -0.01039425 | -0.009417 | 10.4% | ZPF `rs80` |
| HEG3D/bcc_64_P_64_0_90 | -0.00927385 | -0.008457 | 9.7% | ZPF `rs90` |
| HEG3D/bcc_64_P_64_0_100 | -0.00837347 | -0.007680 | 9.0% | ZPF `rs100` |
| HEG3D/bcc_64_P_64_0_125 | -0.00674201 | -0.006243 | 8.0% | ZPF `rs125` |
| HEG3D/bcc_216_P_108_108_80 | -0.01038411 | -0.009376 | 10.7% | ZPF `rs80` |
| HEG3D/bcc_216_P_108_108_90 | -0.00926527 | -0.008436 | 9.8% | ZPF `rs90` |
| HEG3D/bcc_216_P_108_108_100 | -0.00836609 | -0.007659 | 9.2% | ZPF `rs100` |
| HEG3D/bcc_216_P_108_108_125 | -0.00673664 | -0.006235 | 8.0% | ZPF `rs125` |
| HEG3D/bcc_216_P_216_0_80 | -0.01038411 | -0.009391 | 10.6% | ZPF `rs80` |
| HEG3D/bcc_216_P_216_0_90 | -0.00926527 | -0.008435 | 9.8% | ZPF `rs90` |
| HEG3D/bcc_216_P_216_0_100 | -0.00836609 | -0.007658 | 9.2% | ZPF `rs100` |
| HEG3D/bcc_216_P_216_0_125 | -0.00673664 | -0.006235 | 8.0% | ZPF `rs125` |
| HEG3D/bcc_512_P_256_256_80 | -0.01038164 | -0.009384 | 10.6% | ZPF `rs80` |
| HEG3D/bcc_512_P_256_256_90 | -0.00926319 | -0.008431 | 9.9% | ZPF `rs90` |
| HEG3D/bcc_512_P_256_256_100 | -0.00836429 | -0.007656 | 9.3% | ZPF `rs100` |
| HEG3D/bcc_512_P_256_256_125 | -0.00673533 | -0.006232 | 8.1% | ZPF `rs125` |
| HEG3D/bcc_512_P_512_0_80 | -0.01038164 | -0.009389 | 10.6% | ZPF `rs80` |
| HEG3D/bcc_512_P_512_0_90 | -0.00926319 | -0.008433 | 9.8% | ZPF `rs90` |
| HEG3D/bcc_512_P_512_0_100 | -0.00836429 | -0.007658 | 9.2% | ZPF `rs100` |
| HEG3D/bcc_512_P_512_0_125 | -0.00673533 | -0.006233 | 8.1% | ZPF `rs125` |
| HEG3D/fcc_130_P_65_65_30 | -0.02671769 | -0.022663 | 17.9% | ZPF `rs30` |
| HEG3D/fcc_130_P_65_65_40 | -0.02026624 | -0.017630 | 15.0% | ZPF `rs40` |
| HEG3D/fcc_130_P_65_65_50 | -0.01635015 | -0.014452 | 13.1% | ZPF `rs50` |
| HEG3D/fcc_130_P_65_65_60 | -0.01371506 | -0.012261 | 11.9% | ZPF `rs60` |
| HEG3D/fcc_130_P_65_65_70 | -0.01181834 | -0.010655 | 10.9% | ZPF `rs70` |
| HEG3D/fcc_130_P_65_65_80 | -0.01038694 | -0.009427 | 10.2% | ZPF `rs80` |
| HEG3D/fcc_130_P_65_65_100 | -0.00836815 | -0.007670 | 9.1% | ZPF `rs100` |
| HEG3D/fcc_136_P_85_51_30 | -0.02669737 | -0.022613 | 18.1% | ZPF `rs40` |
| HEG3D/fcc_136_P_85_51_40 | -0.02026541 | -0.017604 | 15.1% | ZPF `rs40` |
| HEG3D/fcc_136_P_85_51_50 | -0.01634955 | -0.014437 | 13.2% | ZPF `rs50` |
| HEG3D/fcc_136_P_85_51_60 | -0.01371459 | -0.012250 | 12.0% | ZPF `rs60` |
| HEG3D/fcc_136_P_85_51_70 | -0.01181796 | -0.010648 | 11.0% | ZPF `rs70` |
| HEG3D/fcc_136_P_85_51_80 | -0.01038662 | -0.009422 | 10.2% | ZPF `rs80` |
| HEG3D/fcc_137_P_137_0_30 | -0.02645750 | -0.022519 | 17.5% | ZPF `rs60` |
| HEG3D/fcc_137_P_137_0_40 | -0.02020744 | -0.017575 | 15.0% | ZPF `rs60` |
| HEG3D/fcc_137_P_137_0_50 | -0.01634083 | -0.014430 | 13.2% | ZPF `rs60` |
| HEG3D/fcc_137_P_137_0_60 | -0.01371451 | -0.012252 | 11.9% | ZPF `rs60` |
| HEG3D/fcc_137_P_137_0_70 | -0.01181790 | -0.010653 | 10.9% | ZPF `rs70` |
| HEG3D/fcc_137_P_137_0_80 | -0.01038657 | -0.009428 | 10.2% | ZPF `rs80` |
| HEG3D/fcc_137_P_137_0_100 | -0.00836788 | -0.007674 | 9.0% | ZPF `rs100` |
| HEG3D/fcc_140_P_105_35_30 | -0.02666312 | -0.022589 | 18.0% | ZPF `rs40` |
| HEG3D/fcc_140_P_105_35_40 | -0.02026489 | -0.017596 | 15.2% | ZPF `rs40` |
| HEG3D/fcc_140_P_105_35_50 | -0.01634917 | -0.014434 | 13.3% | ZPF `rs50` |
| HEG3D/fcc_140_P_105_35_60 | -0.01371430 | -0.012249 | 12.0% | ZPF `rs60` |
| HEG3D/fcc_140_P_105_35_70 | -0.01181773 | -0.010648 | 11.0% | ZPF `rs70` |
| HEG3D/fcc_140_P_105_35_80 | -0.01038643 | -0.009422 | 10.2% | ZPF `rs80` |
| HEG3D/fcc_140_P_105_35_100 | -0.00836778 | -0.007668 | 9.1% | ZPF `rs100` |
| HEG3D/fcc_152_P_133_19_30 | -0.02659824 | -0.022454 | 18.5% | ZPF `rs50` |
| HEG3D/fcc_152_P_133_19_40 | -0.02025275 | -0.017502 | 15.7% | ZPF `rs50` |
| HEG3D/fcc_152_P_133_19_50 | -0.01634816 | -0.014362 | 13.8% | ZPF `rs50` |
| HEG3D/fcc_152_P_133_19_60 | -0.01371352 | -0.012189 | 12.5% | ZPF `rs60` |
| HEG3D/fcc_152_P_133_19_70 | -0.01181710 | -0.010596 | 11.5% | ZPF `rs70` |
| HEG3D/fcc_152_P_133_19_80 | -0.01038591 | -0.009377 | 10.8% | ZPF `rs80` |
| HEG3D/fcc_169_P_169_0_30 | -0.02646036 | -0.022453 | 17.8% | ZPF `rs60` |
| HEG3D/fcc_169_P_169_0_40 | -0.02020708 | -0.017520 | 15.3% | ZPF `rs60` |
| HEG3D/fcc_169_P_169_0_50 | -0.01633933 | -0.014379 | 13.6% | ZPF `rs60` |
| HEG3D/fcc_169_P_169_0_60 | -0.01371260 | -0.012208 | 12.3% | ZPF `rs60` |
| HEG3D/fcc_169_P_169_0_70 | -0.01181636 | -0.010655 | 10.9% | ZPF `rs70` |
| HEG3D/fcc_169_P_169_0_80 | -0.01038530 | -0.009430 | 10.1% | ZPF `rs80` |
| HEG3D/fcc_178_P_89_89_30 | -0.02670089 | -0.022609 | 18.1% | ZPF `rs40` |
| HEG3D/fcc_178_P_89_89_40 | -0.02026117 | -0.017600 | 15.1% | ZPF `rs40` |
| HEG3D/fcc_178_P_89_89_50 | -0.01634644 | -0.014434 | 13.3% | ZPF `rs50` |
| HEG3D/fcc_178_P_89_89_60 | -0.01371218 | -0.012247 | 12.0% | ZPF `rs60` |
| HEG3D/fcc_178_P_89_89_70 | -0.01181603 | -0.010646 | 11.0% | ZPF `rs70` |
| HEG3D/fcc_178_P_89_89_80 | -0.01038502 | -0.009419 | 10.3% | ZPF `rs80` |
| HEG3D/fcc_178_P_89_89_100 | -0.00836675 | -0.007666 | 9.1% | ZPF `rs100` |
| HEG3D/fcc_181_P_181_0_30 | -0.02645247 | -0.022510 | 17.5% | ZPF `rs60` |
| HEG3D/fcc_181_P_181_0_40 | -0.02020371 | -0.017569 | 15.0% | ZPF `rs60` |
| HEG3D/fcc_181_P_181_0_50 | -0.01633787 | -0.014426 | 13.3% | ZPF `rs60` |
| HEG3D/fcc_181_P_181_0_60 | -0.01371205 | -0.012248 | 12.0% | ZPF `rs60` |
| HEG3D/fcc_181_P_181_0_70 | -0.01181593 | -0.010650 | 11.0% | ZPF `rs70` |
| HEG3D/fcc_181_P_181_0_80 | -0.01038494 | -0.009426 | 10.2% | ZPF `rs80` |
| HEG3D/fcc_181_P_181_0_100 | -0.00836669 | -0.007672 | 9.1% | ZPF `rs100` |
| HEG3D/fcc_184_P_115_69_30 | -0.02669635 | -0.022623 | 18.0% | ZPF `rs40` |
| HEG3D/fcc_184_P_115_69_40 | -0.02026073 | -0.017609 | 15.1% | ZPF `rs40` |
| HEG3D/fcc_184_P_115_69_50 | -0.01634611 | -0.014440 | 13.2% | ZPF `rs50` |
| HEG3D/fcc_184_P_115_69_60 | -0.01371193 | -0.012252 | 11.9% | ZPF `rs60` |
| HEG3D/fcc_184_P_115_69_70 | -0.01181583 | -0.010649 | 11.0% | ZPF `rs70` |
| HEG3D/fcc_184_P_115_69_80 | -0.01038485 | -0.009421 | 10.2% | ZPF `rs80` |
| HEG3D/fcc_184_P_161_23_30 | -0.02659706 | -0.022461 | 18.4% | ZPF `rs50` |
| HEG3D/fcc_184_P_161_23_40 | -0.02025082 | -0.017503 | 15.7% | ZPF `rs50` |
| HEG3D/fcc_184_P_161_23_50 | -0.01634611 | -0.014362 | 13.8% | ZPF `rs50` |
| HEG3D/fcc_184_P_161_23_60 | -0.01371193 | -0.012188 | 12.5% | ZPF `rs60` |
| HEG3D/fcc_184_P_161_23_70 | -0.01181583 | -0.010594 | 11.5% | ZPF `rs70` |
| HEG3D/fcc_184_P_161_23_80 | -0.01038485 | -0.009373 | 10.8% | ZPF `rs80` |
| HEG3D/fcc_188_P_141_47_30 | -0.02666319 | -0.022604 | 18.0% | ZPF `rs40` |
| HEG3D/fcc_188_P_141_47_40 | -0.02026044 | -0.017603 | 15.1% | ZPF `rs40` |
| HEG3D/fcc_188_P_141_47_50 | -0.01634590 | -0.014437 | 13.2% | ZPF `rs50` |
| HEG3D/fcc_188_P_141_47_60 | -0.01371177 | -0.012252 | 11.9% | ZPF `rs60` |
| HEG3D/fcc_188_P_141_47_70 | -0.01181570 | -0.010648 | 11.0% | ZPF `rs70` |
| HEG3D/fcc_188_P_141_47_80 | -0.01038475 | -0.009423 | 10.2% | ZPF `rs80` |
| HEG3D/fcc_188_P_141_47_100 | -0.00836655 | -0.007668 | 9.1% | ZPF `rs100` |
| HEG3D/fcc_216_P_189_27_30 | -0.02658911 | -0.022432 | 18.5% | ZPF `rs50` |
| HEG3D/fcc_216_P_189_27_40 | -0.02024746 | -0.017487 | 15.8% | ZPF `rs50` |
| HEG3D/fcc_216_P_189_27_50 | -0.01634467 | -0.014353 | 13.9% | ZPF `rs50` |
| HEG3D/fcc_216_P_189_27_60 | -0.01371081 | -0.012183 | 12.5% | ZPF `rs60` |
| HEG3D/fcc_216_P_189_27_70 | -0.01181493 | -0.010586 | 11.6% | ZPF `rs70` |
| HEG3D/fcc_216_P_189_27_80 | -0.01038411 | -0.009371 | 10.8% | ZPF `rs80` |
| HEG3D/fcc_226_P_113_113_30 | -0.02670421 | -0.022627 | 18.0% | ZPF `rs40` |
| HEG3D/fcc_226_P_113_113_40 | -0.02025826 | -0.017608 | 15.0% | ZPF `rs40` |
| HEG3D/fcc_226_P_113_113_50 | -0.01634430 | -0.014438 | 13.2% | ZPF `rs50` |
| HEG3D/fcc_226_P_113_113_60 | -0.01371053 | -0.012250 | 11.9% | ZPF `rs60` |
| HEG3D/fcc_226_P_113_113_70 | -0.01181470 | -0.010646 | 11.0% | ZPF `rs70` |
| HEG3D/fcc_226_P_113_113_80 | -0.01038392 | -0.009420 | 10.2% | ZPF `rs80` |
| HEG3D/fcc_226_P_113_113_100 | -0.00836595 | -0.007665 | 9.1% | ZPF `rs100` |
| HEG3D/fcc_229_P_229_0_30 | -0.02643613 | -0.022460 | 17.7% | ZPF `rs60` |
| HEG3D/fcc_229_P_229_0_40 | -0.02019638 | -0.017538 | 15.2% | ZPF `rs60` |
| HEG3D/fcc_229_P_229_0_50 | -0.01633436 | -0.014404 | 13.4% | ZPF `rs60` |
| HEG3D/fcc_229_P_229_0_60 | -0.01371045 | -0.012233 | 12.1% | ZPF `rs60` |
| HEG3D/fcc_229_P_229_0_70 | -0.01181463 | -0.010638 | 11.1% | ZPF `rs70` |
| HEG3D/fcc_229_P_229_0_80 | -0.01038387 | -0.009416 | 10.3% | ZPF `rs80` |
| HEG3D/fcc_229_P_229_0_100 | -0.00836591 | -0.007665 | 9.1% | ZPF `rs100` |
| HEG3D/fcc_232_P_145_87_30 | -0.02669076 | -0.022612 | 18.0% | ZPF `rs40` |
| HEG3D/fcc_232_P_145_87_40 | -0.02025798 | -0.017602 | 15.1% | ZPF `rs40` |
| HEG3D/fcc_232_P_145_87_50 | -0.01634409 | -0.014435 | 13.2% | ZPF `rs50` |
| HEG3D/fcc_232_P_145_87_60 | -0.01371037 | -0.012248 | 11.9% | ZPF `rs60` |
| HEG3D/fcc_232_P_145_87_70 | -0.01181457 | -0.010645 | 11.0% | ZPF `rs70` |
| HEG3D/fcc_232_P_145_87_80 | -0.01038382 | -0.009419 | 10.2% | ZPF `rs80` |
| HEG3D/fcc_244_P_183_61_30 | -0.02666136 | -0.022537 | 18.3% | ZPF `rs40` |
| HEG3D/fcc_244_P_183_61_40 | -0.02025746 | -0.017537 | 15.5% | ZPF `rs40` |
| HEG3D/fcc_244_P_183_61_50 | -0.01634371 | -0.014339 | 14.0% | ZPF `rs50` |
| HEG3D/fcc_244_P_183_61_60 | -0.01371008 | -0.012202 | 12.4% | ZPF `rs60` |
| HEG3D/fcc_244_P_183_61_70 | -0.01181434 | -0.010573 | 11.7% | ZPF `rs70` |
| HEG3D/fcc_244_P_183_61_80 | -0.01038362 | -0.009381 | 10.7% | ZPF `rs80` |
| HEG3D/fcc_244_P_183_61_100 | -0.00836573 | -0.007640 | 9.5% | ZPF `rs100` |
| HEG3D/fcc_274_P_137_137_30 | -0.02670247 | -0.022624 | 18.0% | ZPF `rs40` |
| HEG3D/fcc_274_P_137_137_40 | -0.02025637 | -0.017606 | 15.1% | ZPF `rs40` |
| HEG3D/fcc_274_P_137_137_50 | -0.01634291 | -0.014435 | 13.2% | ZPF `rs50` |
| HEG3D/fcc_274_P_137_137_60 | -0.01370946 | -0.012247 | 11.9% | ZPF `rs60` |
| HEG3D/fcc_274_P_137_137_70 | -0.01181383 | -0.010644 | 11.0% | ZPF `rs70` |
| HEG3D/fcc_274_P_137_137_80 | -0.01038321 | -0.009418 | 10.2% | ZPF `rs80` |
| HEG3D/rect-3x3x2_36_P_18_18_30 | -0.02679068 | -0.022726 | 17.9% | ZPF `rs30` |
| HEG3D/rect-3x3x2_36_P_18_18_50 | -0.01638614 | -0.014498 | 13.0% | ZPF `rs50` |
| HEG3D/rect-3x3x2_36_P_18_18_80 | -0.01040546 | -0.009456 | 10.0% | ZPF `rs80` |
| HEG3D/rect-3x3x2_36_P_18_18_86.6 | -0.00963639 | -0.008790 | 9.6% | ZPF `rs86.6` |
| HEG3D/rect-3x3x2_36_P_18_18_86.7 | -0.00963668 | -0.008781 | 9.7% | ZPF `rs90` |
| HEG3D/rect-3x3x2_36_P_18_18_86.8 | -0.00962558 | -0.008772 | 9.7% | ZPF `rs90` |
| HEG3D/rect-3x3x2_36_P_18_18_86.9 | -0.00961450 | -0.008762 | 9.7% | ZPF `rs90` |
| HEG3D/rect-3x3x2_36_P_18_18_87 | -0.00960345 | -0.008753 | 9.7% | ZPF `rs90` |
| HEG3D/rect-3x3x2_36_P_18_18_87.1 | -0.00959242 | -0.008744 | 9.7% | ZPF `rs90` |
| HEG3D/rect-3x3x2_36_P_18_18_100 | -0.00838163 | -0.007693 | 9.0% | ZPF `rs100` |
| HEG3D/sc_7_P_7_0_50 | -0.01655160 | -0.014661 | 12.9% | ZPF `rs80` |
| HEG3D/sc_7_P_7_0_100 | -0.00845888 | -0.007747 | 9.2% | ZPF `rs100` |
| HEG3D/sc_14_P_7_7_30 | -0.02691772 | -0.022976 | 17.2% | ZPF `rs40` |
| HEG3D/sc_14_P_7_7_40 | -0.02042182 | -0.017831 | 14.5% | ZPF `rs40` |
| HEG3D/sc_14_P_7_7_50 | -0.01646436 | -0.014629 | 12.5% | ZPF `rs50` |
| HEG3D/sc_14_P_7_7_60 | -0.01380341 | -0.012382 | 11.5% | ZPF `rs60` |
| HEG3D/sc_14_P_7_7_70 | -0.01188941 | -0.010749 | 10.6% | ZPF `rs70` |
| HEG3D/sc_14_P_7_7_80 | -0.01044571 | -0.009502 | 9.9% | ZPF `rs80` |
| HEG3D/sc_14_P_7_7_90 | -0.00931739 | -0.008522 | 9.3% | ZPF `rs90` |
| HEG3D/sc_14_P_7_7_100 | -0.00841093 | -0.007730 | 8.8% | ZPF `rs100` |
| HEG3D/sc_19_P_19_0_50 | -0.01642052 | -0.014567 | 12.7% | ZPF `rs60` |
| HEG3D/sc_19_P_19_0_100 | -0.00839831 | -0.007719 | 8.8% | ZPF `rs100` |
| HEG3D/sc_27_P_27_0_50 | -0.01639434 | -0.014580 | 12.4% | ZPF `rs60` |
| HEG3D/sc_27_P_27_0_70 | -0.01185106 | -0.010750 | 10.2% | ZPF `rs70` |
| HEG3D/sc_27_P_27_0_90 | -0.00929056 | -0.008532 | 8.9% | ZPF `rs90` |
| HEG3D/sc_54_P_27_27_20 | -0.03924936 | -0.032052 | 22.5% | ZPF `rs30` |
| HEG3D/sc_54_P_27_27_50 | -0.01636955 | -0.014502 | 12.9% | ZPF `rs50` |
| HEG3D/sc_54_P_27_27_100 | -0.00837541 | -0.007692 | 8.9% | ZPF `rs100` |
| HEG3D/sc_66_P_33_33_20 | -0.03919462 | -0.031902 | 22.9% | ZPF `rs40` |
| HEG3D/sc_114_P_57_57_20 | -0.03913480 | -0.031799 | 23.1% | ZPF `rs40` |
| HEG3D/sc_128_P_64_64_110 | -0.00762897 | -0.007112 | 7.3% | ZPF `rs110` |
| HEG3D/sc_128_P_64_64_200 | -0.00426321 | -0.004062 | 5.0% | ZPF `rs200` |
| HEG3D/sc_162_P_81_81_20 | -0.03916885 | -0.031514 | 24.3% | ZPF `rs30` |
| HEG3D/sc_246_P_123_123_20 | -0.03912259 | -0.031752 | 23.2% | ZPF `rs40` |

### Electron gas in 2D (Ha per electron)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| HEG2D/square_21_P_21_0_20 | -0.05105370 | -0.046508 | 9.8% | ZPF-2D `rs50` |
| HEG2D/square_21_P_21_0_30 | -0.03457410 | -0.032047 | 7.9% | ZPF-2D `rs50` |
| HEG2D/square_21_P_21_0_40 | -0.02613240 | -0.024498 | 6.7% | ZPF-2D `rs50` |
| HEG2D/square_21_P_21_0_75 | -0.01412630 | -0.013497 | 4.7% | ZPF-2D `rs75` |
| HEG2D/square_26_P_13_13_10 | -0.10017330 | -0.085738 | 16.8% | ZPF-2D `rs20` |
| HEG2D/square_26_P_13_13_20 | -0.05138790 | -0.046455 | 10.6% | ZPF-2D `rs20` |
| HEG2D/square_26_P_13_13_30 | -0.03461340 | -0.032015 | 8.1% | ZPF-2D `rs30` |
| HEG2D/square_26_P_13_13_50 | -0.02100280 | -0.019825 | 5.9% | ZPF-2D `rs50` |
| HEG2D/square_37_P_37_0_20 | -0.05101990 | -0.046323 | 10.1% | ZPF-2D `rs50` |
| HEG2D/square_37_P_37_0_30 | -0.03456410 | -0.031961 | 8.1% | ZPF-2D `rs50` |
| HEG2D/square_37_P_37_0_40 | -0.02612960 | -0.024453 | 6.9% | ZPF-2D `rs50` |
| HEG2D/square_37_P_37_0_75 | -0.01412630 | -0.013480 | 4.8% | ZPF-2D `rs75` |
| HEG2D/square_42_P_21_21_10 | -0.10035370 | -0.085783 | 17.0% | ZPF-2D `rs20` |
| HEG2D/square_42_P_21_21_20 | -0.05138790 | -0.046432 | 10.7% | ZPF-2D `rs20` |
| HEG2D/square_42_P_21_21_30 | -0.03461340 | -0.031994 | 8.2% | ZPF-2D `rs30` |
| HEG2D/square_42_P_21_21_50 | -0.02100280 | -0.019827 | 5.9% | ZPF-2D `rs50` |
| HEG2D/square_57_P_57_0_20 | -0.05099860 | -0.046223 | 10.3% | ZPF-2D `rs50` |
| HEG2D/square_57_P_57_0_30 | -0.03455770 | -0.031918 | 8.3% | ZPF-2D `rs50` |
| HEG2D/square_57_P_57_0_40 | -0.02612780 | -0.024425 | 7.0% | ZPF-2D `rs50` |
| HEG2D/square_57_P_57_0_75 | -0.01412630 | -0.013472 | 4.9% | ZPF-2D `rs75` |
| HEG2D/square_58_P_29_29_10 | -0.10023570 | -0.085552 | 17.2% | ZPF-2D `rs20` |
| HEG2D/square_58_P_29_29_20 | -0.05138790 | -0.046371 | 10.8% | ZPF-2D `rs20` |
| HEG2D/square_58_P_29_29_30 | -0.03461340 | -0.031974 | 8.3% | ZPF-2D `rs30` |
| HEG2D/square_58_P_29_29_50 | -0.02100280 | -0.019819 | 6.0% | ZPF-2D `rs50` |
| HEG2D/square_69_P_69_0_20 | -0.05101830 | -0.046278 | 10.2% | ZPF-2D `rs50` |
| HEG2D/square_69_P_69_0_30 | -0.03456360 | -0.031942 | 8.2% | ZPF-2D `rs50` |
| HEG2D/square_69_P_69_0_40 | -0.02612950 | -0.024432 | 6.9% | ZPF-2D `rs50` |
| HEG2D/square_69_P_69_0_75 | -0.01412630 | -0.013464 | 4.9% | ZPF-2D `rs75` |
| HEG2D/square_74_P_37_37_10 | -0.10029740 | -0.085567 | 17.2% | ZPF-2D `rs20` |
| HEG2D/square_74_P_37_37_20 | -0.05138790 | -0.046294 | 11.0% | ZPF-2D `rs20` |
| HEG2D/square_74_P_37_37_30 | -0.03461340 | -0.031971 | 8.3% | ZPF-2D `rs30` |
| HEG2D/square_74_P_37_37_50 | -0.02100280 | -0.019756 | 6.3% | ZPF-2D `rs50` |
| HEG2D/square_90_P_45_45_30 | -0.03461340 | -0.031905 | 8.5% | ZPF-2D `rs30` |
| HEG2D/square_113_P_113_0_20 | -0.05100420 | -0.046225 | 10.3% | ZPF-2D `rs50` |
| HEG2D/square_113_P_113_0_30 | -0.03455940 | -0.031841 | 8.5% | ZPF-2D `rs50` |
| HEG2D/square_113_P_113_0_40 | -0.02612830 | -0.024414 | 7.0% | ZPF-2D `rs50` |
| HEG2D/square_113_P_113_0_75 | -0.01412630 | -0.013444 | 5.1% | ZPF-2D `rs75` |
| HEG2D/square_114_P_57_57_10 | -0.10026180 | -0.085358 | 17.5% | ZPF-2D `rs20` |
| HEG2D/square_114_P_57_57_20 | -0.05138790 | -0.046247 | 11.1% | ZPF-2D `rs20` |
| HEG2D/square_114_P_57_57_30 | -0.03461340 | -0.031895 | 8.5% | ZPF-2D `rs30` |
| HEG2D/square_114_P_57_57_50 | -0.02100280 | -0.019772 | 6.2% | ZPF-2D `rs50` |
| HEG2D/triangular_16_P_16_0_30 | -0.03461750 | -0.031991 | 8.2% | ZPF-2D `rs30` |
| HEG2D/triangular_91_P_91_0_30 | -0.03461340 | -0.031943 | 8.4% | ZPF-2D `rs30` |
| HEG2D/triangular_91_P_91_0_40 | -0.02617900 | -0.024442 | 7.1% | ZPF-2D `rs40` |
| HEG2D/triangular_169_P_169_0_30 | -0.03461340 | -0.031921 | 8.4% | ZPF-2D `rs30` |

### Hydrogen chains (Ha per atom)

| instance | floor | best energy | gap | proof |
| --- | ---: | ---: | ---: | --- |
| Hchain/chain_16_O_R1.51178_sto3g | -0.52693290 | -0.525459 | 0.28% | PQGT |
| Hchain/chain_20_O_R3.6_sto6g | -0.48301090 | -0.481979 | 0.21% | PQGT |
| Hchain/chain_22_O_R1.4_sto6g | -0.51626900 | -0.514457 | 0.35% | PQGT |
| Hchain/chain_22_O_R1.8_sto6g | -0.54341350 | -0.541207 | 0.41% | PQGT |
| Hchain/chain_22_O_R1_sto6g | -0.35923640 | -0.357508 | 0.48% | PQGT |
| Hchain/chain_22_O_R2.8_sto6g | -0.50819960 | -0.505325 | 0.57% | PQGT |
| Hchain/chain_30_O_R1.2_sto6g | -0.46465310 | -0.461805 | 0.62% | PQGT |
| Hchain/chain_30_O_R1.4_sto6g | -0.51620600 | -0.513206 | 0.58% | PQGT |
| Hchain/chain_30_O_R1.6_sto6g | -0.53797680 | -0.534978 | 0.56% | PQGT |
| Hchain/chain_30_O_R1.8_sto6g | -0.54419500 | -0.540990 | 0.59% | PQGT |
| Hchain/chain_30_O_R1_sto6g | -0.35400050 | -0.351888 | 0.6% | PQGT |
| Hchain/chain_30_O_R2.4_sto6g | -0.52658410 | -0.523118 | 0.66% | PQGT |
| Hchain/chain_30_O_R2.8_sto6g | -0.50901800 | -0.505404 | 0.72% | PQGT |
| Hchain/chain_30_O_R2_sto6g | -0.54223130 | -0.538552 | 0.68% | PQGT |
| Hchain/chain_30_O_R3.2_sto6g | -0.49437150 | -0.491303 | 0.62% | PQGT |
| Hchain/chain_30_O_R3.6_sto6g | -0.48362020 | -0.482020 | 0.33% | PQGT |
