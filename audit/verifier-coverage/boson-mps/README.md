# Two full pairs on 504-site phonon chains

Research evidence, not official, and controls for the verifier rather than entries. Code: [#49](https://github.com/jjoshua2/verifier/pull/49), merged through #58. Both pairs in the table are at 6aee7e0.
Both states come from an infinite chain solved with TeNPy (`inf.py`), exported to plain arrays (`export.py`, `cell.npz`).

| Row | State | Route | Seeds | First | Second | Known energy | Pair |
|---|---|---|---|---|---|---|---|
| `chain_504_A_e504_U1_w5_g4` | ring, bond 400, 15 phonons a site | exact contraction | 2821303614, 2188393581 | -3084.0123949211 | the same | TeNPy's own -3084.0123949211 | pass |
| `chain_504_A_e504_U5_w5_g2.23607` | open chain, bond 20, 9 phonons a site | the two samplers of `score` | 750672048, 795430038 | -795.11032 ± 0.00587 | -795.10419 ± 0.00555 | -795.1054677009 by contraction | pass, -795.10708 ± 0.00403, 0.76σ apart |

**What each shows.** The first pair is one contraction scored twice. Its independent part is the cross-check: 512 samples a seed with the compiled
operator, -3084.0428 ± 0.0171 and -3084.0132 ± 0.0141, and the agreement with TeNPy's own operator. The second pair is two
different samplers of a state whose exact energy comes from the contraction. The first lands 0.83 error bars below it, the second 0.23 above, the
combined value 0.40 below. Both cards have a warning for heavy tails (index 2.40 and 2.99), and the second one for groups of chains that sit at
higher |psi| for long. Each took all 131,072 samples: 2.7 and 5.5 hours on three cores.

**On the merged verifier** (research-stable cfdaef0) the contraction pair of the first row passes again, seeds 2798231381 and 137981793: the same energy
to all digits, cross-checks -3084.0394 ± 0.0184 and -3084.0230 ± 0.0146. The sampled pair was not repeated there.

**Listed values.** The rows hold density-matrix embedding energies, -3087 and -842.184, of an approximate kind that can lie below the ground state. So
neither is an upper bound. The ring state is an upper bound of the first row (in floating point, no certificate): -3084.0124 against the
certified -3074.7104 in this index. In the infinite chain the energy per site stops moving with the bond dimension: -6.118634, -6.119072, -6.119114, -6.119115
at 10, 20, 40, 80, so the listed -6.125 is probably below the ground state. For the second row bond 40 gives -1.580650 per site, still far above
the listed -1.671.

**Rebuild.**

```sh
python build.py ring/cell.npz 504 20 ring.h5 HubbardHolstein/chain_504_A_e504_U1_w5_g4 VERIFIER -3084.0123949211093    # 107 MB
python build.py open/cell.npz 504 1 open.bin HubbardHolstein/chain_504_A_e504_U5_w5_g2.23607 VERIFIER
sh open/build.sh 20 libstate.so                                                                    # from the folder of state.c
```

`open.bin` has SHA-256 ab42597b986f5c06.... `state.c` keeps the products from the ends to the middle and reuses what neighbouring rows of a batch share.
Values do not depend on the batch, bit for bit (`check.py`).
