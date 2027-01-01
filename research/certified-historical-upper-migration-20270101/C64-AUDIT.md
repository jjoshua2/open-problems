# Supplementary C64 ten-row historical exact upper reconciliation

Read-only, 2027-01-01. Scope: all ten published exact C64 trial endpoints at immutable proof commit 211db817f038dc03d2abd31389ed10dd028c7c16, not new candidate arithmetic. Current research-index pinned 8a29f991d21a01d8f3d051d25c26b87aae3105b4; explicit upper blob b8450f4183ca2fb8f049ba7820bdd02b7a573c96, active lower CSV e62e795968c0c28c730a4c78d1324512d4bb8c86. Search exact ID rows, excluding descriptive/suffix-qualified historical/control rows as active. Where multiple plain IDs occur, compare minimum exact numerical upper; all are retained historically.

| ID | C64 independently certified outward Ha/e | Storage total (exact multiplication by N) Ha | Strongest current plain explicit U | Current active lower Ha/e; total Ha | disposition |
|---|---:|---:|---|---|---|
| HEG2D/square_18_P_9_9_0.1 | 40.1387686195 | 722.4978351510 | 722416629132848/18000000000000 Ha/e; 722.416629132848 Ha total | 72169/1800; 72169/100 | stronger current |
| HEG2D/square_18_P_9_9_0.5 | 0.5077639602 | 9.1397512836 | 9114238202352/18000000000000 Ha/e; 9.114238202352 Ha total | 143487/1000000; 1291383/500000 | stronger current |
| HEG2D/square_18_P_9_9_1 | -0.2366919483 | -4.2604550694 | absent | -55851/125000; -502659/62500 | missing explicit |
| HEG2D/square_18_P_9_9_2 | -0.2465671528 | -4.4382087504 | absent | -183839/500000; -1654551/250000 | missing explicit |
| HEG2D/square_26_P_13_13_0.1 | 45.8316605945 | 1191.6231754570 | 1191187635880013/26000000000000 Ha/e; 1191.187635880013 Ha total | 116627/2600; 116627/100 | stronger current |
| HEG2D/square_26_P_13_13_0.5 | 0.7680309342 | 19.9688042892 | 19769206909583/26000000000000 Ha/e; 19.769206909583 Ha total | 1043/3125; 27118/3125 | stronger current |
| HEG2D/square_26_P_13_13_1 | -0.1563867256 | -4.0660548656 | absent | -204639/500000; -2660307/250000 | missing explicit |
| HEG2D/square_42_P_21_21_0.1 | 42.2160950972 | 1773.0759940824 | 1772514792541819/42000000000000 Ha/e; 1772.514792541819 Ha total | 72071/1750; 216213/125 | stronger current |
| HEG2D/square_42_P_21_21_0.5 | 0.6462652232 | 27.1431393744 | 149407698127/210000000000 Ha/e; 149407698127/5000000000 Ha | 42333/200000; 888993/100000 | historical stronger |
| HEG2D/square_42_P_21_21_1 | -0.1734621910 | -7.2854120220 | -514741201/4000000000 Ha/e; -10809565221/2000000000 Ha | -27277/62500; -572817/31250 | historical stronger |

All endpoints remain above exact active lower. All 10 are same literal square periodic Gamma balanced HEG2D full 2D Coulomb 1/r (not log) with neutral Madelung, no basis truncation of Hamiltonian; finite determinant trial support is exact variational expectation. N_up=N_dn=N/2 as listed source. Physical Ha/e is multiplied by literal N to produce the raw official total-storage Ha; decimal source bounds are exact rational outward ticks, not approximate sample centers.

## Current official metadata reauthentication

Official repository quantum-many-body-leaderboard/quantum-many-body-leaderboard, data/HEG2D/<ID basename>.json. Old immutable pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16 and live matched original official-readback.txt Git 0c92cf1f508fe39225cc805490d6d0615873d2f2. Fresh official main and immutable 05ae8fd7ab5a4e4baf336d4f658590397ecec1fc matching blob IDs below. Full non-result metadata equality against old source JSON checked for all ten, not just ID or filename. Eight differing hashes have same unchanged literal metadata and one additional result row (2→3); other two full blobs unchanged. The additions are not used as rigorous endpoint comparisons.

| ID | old source Git blob | current main and pin Git blob | old/new row count |
|---|---|---|---|
| HEG2D/square_18_P_9_9_0.1 | 60f8b8d9eff649c826490a4e141d0aed9723ab55 | 14da376388d98ba8bceaa7e626abf7ac3f53271b | 2/3 |
| HEG2D/square_18_P_9_9_0.5 | 517bdb8498e148eefd3dd7b0024e3c4aafe271b9 | cd9decfd43cc5e7cbaabe74ec9bc2282d981ae5c | 2/3 |
| HEG2D/square_18_P_9_9_1 | 92bb706e3759c0a8ea8c43cacee12f6b75795a92 | f7e99f168a6606151de3279bcb2a91142d4fd9f0 | 2/3 |
| HEG2D/square_18_P_9_9_2 | 4515097b80019c6b5c919581b0c463dadee2099c | 72acaca3f9f154e0112c96d09be87e27b5d8cc78 | 2/3 |
| HEG2D/square_26_P_13_13_0.1 | a96639d4cd21c68ee96a2edd4ec7f08a4c542a26 | c72a2385c8119694bef133e648b9c45ca1e43258 | 2/3 |
| HEG2D/square_26_P_13_13_0.5 | 4ad1a6fb677b907a1aa2a83a41480c017eed3e37 | 916f0effcf2c66a18b3a72769c2a9332805e14d7 | 2/3 |
| HEG2D/square_26_P_13_13_1 | df2c31e05d4915ee3729e5b9c10d43edb33ce3a0 | df2c31e05d4915ee3729e5b9c10d43edb33ce3a0 | 9/9 |
| HEG2D/square_42_P_21_21_0.1 | b6c7e08cbbee52124dca78e393c2152e0f5cc7b4 | 2a97e3283d41ef093669466da5a0c2cf596f37de | 2/3 |
| HEG2D/square_42_P_21_21_0.5 | d9b0e18bfefd6558d8e0bc9a55dffcef4bb002dd | cc1174609609f761c720701eb0f891274da4326a | 2/3 |
| HEG2D/square_42_P_21_21_1 | 8e8869f48ba7bfc80a562cbcf36b4d395190ff6a | 8e8869f48ba7bfc80a562cbcf36b4d395190ff6a | 5/5 |

## Historical proof and competitive scope
Original source research/certified-heg2d-cid-c64-eight-improvements/independent-audit.md Git 86059b8c01ce1609a238d685b221a27ede3f488a; README Git 1054ffbe530ac934b7180b9e1d077805daf3b096. Raw independently verified archive SHA256 69b69f1bbd4aeea11ac1cae13ca00443351f9abd5bfd465bb2b45611ff27679c, 591639 bytes; exact ordered parts Git 9c8f58b7baee69431be6998e23d5679e3851513a, 35849dc54e1a88cef2c72fd99bac6d6b222cefb9, 49203cc3f00d04962ccfe2794d3df5e1179e4c61, 8d5a4835a1520a2c47aef48624de2db8cbebd156. Independent CAR source 8be9f05884c7536806c44e3f2bd8d77b559b7e51 and log 86d5387f9a131eb609b72d75072b409f9100ec46. Ewald source 5a292b4c9f507f7233e85b95bec8ca2125d26f60. Exact audited 12001 determinants for each N, all ten trial norm/T/grouped V matches, directed Ewald upper and positive gains. Original eight strict improvements over prior #50 actual trial endpoints at d8688a5df70a3d1094d873dda7a69512e0e0f79e, research/deterministic-heg2d-cid README Git ab835e6393010f2cce0aff6996af98507866f0ce. N18 .1/.5/1/2 previous 40.1747994861/.5351232741/−.2164965298/−.2333329251; N26 .1/.5 previous45.8616821233/.7899890238; N42 .1/.5 previous42.2468862913/.6684863831. N26 rs1 and N42 rs1 were original nonwins vs sampled variational central −.19607442 and −.23061042, respectively. No sample center is a strict deterministic energy upper; none of these migrations implies an official leaderboard record or statistical superiority.

Recommend transparent historical migration of N18 rs1, rs2, N26 rs1 (first explicit coverage) and N42 rs.5, rs1 (tighten existing). Preserve historical source, methods, actual comparative results and scope, not new discovery. Five other C64 endpoints strictly dominated by current exact explicit upper. This supplementary reconciliation concerns this exact prior proof only; it does not prove no other stronger archived witnesses exist. Recheck current ledger and any concurrent claims, then retain the strongest source-compatible historical candidate. No target reevaluation, source execution or edits.
