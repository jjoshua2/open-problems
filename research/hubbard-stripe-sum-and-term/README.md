# The Hamiltonian term together with the sum over stripe positions (12x12, 63+63, U = 8)

Paused on 31 December 2026 at 00:40 UTC, after the screen. **No verifier run yet, no energy to quote as a record.**

    Psi(x) = sum_s w_s psi(T_s x),   psi = psi0 (c0 + c.f + ce E0),   E0 = H psi0 / psi0

T_s shifts by s sites across the stripes. psi0 and the response c.f are the state of our open 12x12 entry (official -0.758252(97)). A shift by 6 leaves it unchanged, so there are six positions. Overlap with the copies at 1, 2, 3: 0.6, 0.16, 0.04.

## Screen

1,280 samples in 256 chains, held out by chains (16 parts), change per site against the present state on the same samples:

| | one position | three (1, sqrt 2, 1) | six, equal |
|---|---|---|---|
| nothing refitted | 0 | -0.00046(6) | -0.00064(15) |
| response refitted | -0.00004(2) | -0.00048(6) | -0.00066(16) |
| response and H term | -0.00079(15) | -0.00110(14) | **-0.00126(20)** |

Ridge 100 for the response numbers. It was the best of four on these same held-out parts, so the values are slightly favourable; with the response all but frozen the last row reads -0.00040(8), -0.00088(9), -0.00111(16).
Both parts together give 1.6 times the larger single one (the stop line was 1.3): the gains add. Absolute energy on these few samples: -0.75912(28), present state -0.75786(20).

**A trap we fell into:** the first look left out the numbers that depend on the place in the stripe. The "present state" of that fit was a poorer one and the gains looked twice as large. `cfit.py` prints "check of the reduced state", which must be 1.

## Files

- `csum.py` samples and saves all six positions (E0 of about 100 of the 2,100 hops, drawn with known probability; equal to the exact sum when all are taken). It still uses the classes without the place in the stripe: put `pos=True` into `lfit.groups` before the next run, or repair with `addcols.py`. About 145 s per 256 samples on 4 cores.
- `cfit.py` held-out fit. The cross elements with E0 are read from H on the other function, which has no noise from the drawn hops. `SAVE=out.npz,six,100` writes the state.
- `cpack.py` verifier package, `cscore.py` the verifier's `score` with our own walk (a walk of the state without the term at a drawn position, accepted against the full state; the released walk would need days of burn-in here). **Both are untested.**
- States, samples and the whole work folder: `/mnt/project-files/hubbard-wide/term-plus-stripe-sum/`.

## Next

1. Test `cpack.py` with `logpsi-check` and `cscore.py` on a small run (compare with the released walk on 8x8).
2. `c12_six.npz` or `c12_three.npz` (half the cost), 8,192 samples or more. Estimate: 6 hours for three positions, 12 for six, on 4 cores.
3. If more samples are drawn first: 4,000 would let the response be refitted too.
