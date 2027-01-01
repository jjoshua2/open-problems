# Weight that hides at a nucleus: a stricter check, and which states hold

A state can put nearly all of |psi|^2 in a tiny spot that no chain enters. Its energy is then no upper bound. The verifier looks for that
by moving electrons in its samples: for a one-to-one map T with Jacobian J, R = |psi(T x)|^2 J / |psi(x)|^2 has mean at most 1, so a
large R gives the spot away. Before draft [#55](https://github.com/jjoshua2/verifier/pull/55) three kinds of spot could pass:

- **One spin.** Which electrons moved was drawn from the seed. With both draws from one spin, weight of the other spin passed (4 to 20 of 40 seeds).
- **Two electrons at once** at a nucleus, or meeting anywhere closer than a tenth of their distance.
- **Atoms far apart.** A drawn electron from the far end of a chain leaves an empty place that costs more than the spot gives.

Now the nearest electron of each spin, and the nearest two, go to every nucleus down to 1e-8 of their distance, and the closest pairs to each
other. The nearest stays the nearest when it comes closer, so the maps are one to one. Weight that needs three electrons in one spot is
still not looked for.

**Open hydrogen entries without a basis.** All hold. Only this check was run, on new samples (Metropolis moves of one electron and swaps of two),
with the states at the commits their entries name. No entry was changed. Each state was also spoiled on purpose in four ways, and every
spoiled one failed. This is a screen, not a full pair. The entries #390 to #398 are matrix product states in a basis and can't have such spots.

| Row | Entries | Samples | Maps | Seeds passed | Largest log R |
|---|---|---:|---:|---:|---:|
| `Hchain/chain_4_O_R10_none` | #235, #536 | 8192 | 206 | 40 of 40 | 7.06 |
| `Hchain/chain_4_O_R15_none` | #176 | 8192 | 206 | 40 of 40 | 8.37 |
| `Hchain/chain_6_O_R10_none` | #174, #590 | 8192 | 290 | 40 of 40 | 10.08 |
| `Hchain/chain_6_O_R15_none` | #175 | 8192 | 290 | 40 of 40 | 10.08 |
| `Hchain/chain_8_O_R10_none` | #172, #542 | 8192 | 374 | 40 of 40 | 8.49 |
| `Hchain/chain_8_O_R15_none` | #173, #541 | 8192 | 374 | 40 of 40 | 6.02 |
| `Hchain/chain_10_O_R10_none` | #170, #589 | 8192 | 458 | 40 of 40 | 10.67 |
| `Hchain/chain_10_O_R15_none` | #171 | 8192 | 458 | 40 of 40 | 6.95 |
| `Hchain/chain_30_O_R1.4_none` | #319 | 128 | 1298 | 8 of 8 | 8.24 |
| `Hchain/chain_30_O_R1.6_none` | #320 | 128 | 1298 | 8 of 8 | 8.53 |
| `Hchain/chain_30_O_R1.8_none` | #321 | 128 | 1298 | 8 of 8 | 7.89 |
| `Hchain/chain_30_O_R2_none` | #322 | 128 | 1298 | 8 of 8 | 9.7 |
| `Hchain/chain_30_O_R2.4_none` | #323 | 128 | 1298 | 8 of 8 | 7.1 |
| `Hchain/chain_30_O_R2.8_none` | #324 | 128 | 1298 | 8 of 8 | 6.81 |

**Earlier full pairs of this index.** All hold. Each state was sampled again with both samplers, and the check ran with 40 seeds on each.

| Row | First sampler: seeds passed, largest log R | Second |
|---|---|---|
| `Atom/He_q0_s0_none` | 40 of 40, 5.96 | 40 of 40, 5.93 |
| `Atom/Be_q0_s0_none_ecepp` | 40 of 40, 7.3 | 40 of 40, 7.09 |
| `Atom/C_q0_s2_none_ecepp` | 40 of 40, 7.53 | 40 of 40, 8.39 |
| `Molecule/H2O-cccbdbexp_q0_s0_none_ecepp` | 40 of 40, 7.12 | 40 of 40, 8.65 |
| `Atom/Fe_q0_s4_none_ccecp` | 40 of 40, 11.06 | 40 of 40, 11.28 |
| `Solid/H-bcc-2x2x2_16_P_rs1.31_none` | 40 of 40, 3.45 | 40 of 40, 2.64 |
| `Solid/H-bcc-2x2x2_16_P_rs1.31_none`, trained Jastrow factor | 40 of 40, 2.96 | 40 of 40, 3.07 |
| `Atom/Ar_q0_s0_none` | 40 of 40, 10.0 | 40 of 40, 9.55 |

A good state fails this check about once in a million runs, so a single failure would have meant something.

Code: `hcheck.py` (hydrogen chains), `recheck.py` (states that passed a pair), both with `VERIFIER` set to a checkout of #55, which is in `research-stable` since December 31. Research evidence, not official.
