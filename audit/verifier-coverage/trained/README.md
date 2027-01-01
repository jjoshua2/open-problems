# Full pairs of correlated states on the new kinds of rows

Every pair used the default settings of `run_pair.py`, on a merge of the draft branches #37 to #43, #45, #36, #44 and #47. One CPU core each.
Research evidence, not official, and controls rather than entries. One state is below its listed
energy, the 30 hydrogen atoms, and also below this index's previous -0.5075178. QMBL's verifier does not take that row yet.

| Row | State | Energy known beforehand | Seeds | First | Second | Mean | Pair |
|---|---|---|---|---|---|---|---|
| `Holstein/chain_30_P_f1_w0.5_g1.40712` | six coherent-state clouds around the electron, closed-form energy ([code](holstein/)) | -0.14121301 per site | 4078269552, 2564947237 | -0.14120383(1013) | -0.14121490(1260) | -0.14120817(789) | pass, tails warn |
| `BoseHubbard/square_64_P_b64_U16.8` | Jastrow factor with bound doublons and holes ([code](bosons/)) | none | 3126338259, 818611913 | -0.522627(321) | -0.522737(309) | -0.522684(222) | pass, R-hat and modes warn in the second |
| `Hubbard/chain_24_O_10_8` | product of the exact states of two 12-site halves ([code](tiles/)) | -0.5490549085823 per site | 3048862784, 209029147 | -0.54905490823(21) | -0.54905490844(18) | -0.54905490835(14) | pass, tails warn |
| `Atom/Be_q0_s0_augccpcv5z` | full CI in 24 natural orbitals ([code](tiles/)) | -14.6605806579 | 2521046622, 3552432484 | -14.6605806666(95) | -14.6605806519(44) | -14.6605806545(40) | pass, tails warn |
| `Solid/H-bcc-2x2x2_16_P_rs1.31_none` | plane-wave determinant with a trained Jastrow factor ([code](jastrow/)) | none, the bare determinant has -0.38943 | 592016874, 899777457 | -0.474925(339) | -0.473775(391) | -0.474431(256) | pass, no warnings, 2.2 combined SE apart |
| `Hchain/chain_30_O_R3.6_ccpvqz` | product of full-CI states of three groups of ten atoms, one 1s orbital per atom ([code](tiles/)) | -0.5098140800 per atom | 2468818266, 3645874966 | -0.5098152(27) | -0.5098122(30) | -0.5098138(20) | pass, R-hat warns in both. Listed: -0.5053287 (Hartree-Fock) |
| `Atom/Fe_q0_s4_none_ccecp` | Hartree-Fock determinant with a trained Jastrow factor ([code](jastrow/)) | none, the bare determinant has -122.57164 | 2673014468, 161413778 | -123.23767(129) | -123.23830(132) | -123.23798(92) | pass, no warnings, 0.3 combined SE apart. Listed: -123.3754 |
| `Atom/Ar_q0_s0_none` | Hartree-Fock determinant with exact cusps and a trained Jastrow factor ([code](heavy/)) | none | 2727523678, 27091406 | -527.30032(647) | -527.30159(764) | -527.30085(494) | pass, tails warn, 0.1 combined SE apart. Listed: -527.54407, lower |
| `Atom/Be_q0_s0_augccpcv5z`, all 181 functions, scored with random excitations (draft [#51](https://github.com/jjoshua2/verifier/pull/51)) | product of a core and a valence geminal ([code](geminals/)) | -14.6289036893 | 3009066750, 1146231168 | -14.62225(439) | -14.63003(456) | -14.62599(316) | pass, tails warn. The full-CI state above is lower |

**What failed first.**

- The first Holstein pair stopped after its first score: thermalisation, Geweke z 3.1. Three more scores with other seeds passed that check, and the second pair passed.
- Beryllium failed with the old sampler: acceptance 0.7 %, 22 of 64 chains never moved. Between two hops the state often has amplitude zero by symmetry.
  Draft [#47](https://github.com/jjoshua2/verifier/pull/47) moves two electrons at once for atoms and molecules in a basis, and the row above uses it.
- The first argon pair failed the `decay` check. The fit of the outer orbital had a false bump at 40 bohr, where no sample goes. With no exponent
  below 0.9 in the fit the bump is gone.
- `J1J2/chain_100_P_0.1` with the Haldane-Shastry state (closed form -0.4252648) was stopped: warm-up alone takes 9 hours on one core. No energy.
