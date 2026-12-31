# Equal-spin joint motion: where it stands (2026-12-31, paused until Tuesday, January 5)

The momentum coupling that the local energy asked for, as four radial functions for pairs of equal spin (`h0`, `h2`, `g0`, `g2`) in the pair-motion state. In `state.py` and the compiled engine on fork branch `claude/project-thread-g5l0gb`, checked to 1e-13 (`train/test_like.py`). µHa per electron, 26 electrons, rs 1, common samples:

| State | Below the old plain state `a26_1n.npz` |
|---|---:|
| term put in, best weights, old numbers fixed (`k26_1s.npz`) | 24.4 ± 3.4 |
| all numbers trained, 60 steps (`k26_1n.npz`, use its average) | 41.6 ± 6.4 |

Part of the 41.6 may be longer training of the old numbers. No control run yet. Beyond the spin-0 part, which our open entry branch already uses, the forecast is 10 to 20 (first 4,096 samples, old numbers fixed: 12 to 20 held out). **Not measured for the trained state.** A run of 280 s was too short.

Next, in this order:
1. Spin-0 parts on common samples, about an hour: `pair0.py 160 a26_1n.npz ak26_1n.npz 0.16666667` gives the new psi and psi0 against the old psi. One round takes over 35 s and it prints every 8 rounds. The old psi0 needs the same call with the old state twice (same seed). Make `ak26_1n.npz` with `avgfile.py k26_1n.npz ak26_1n.npz`.
2. If the new psi0 is 15 or more and 3 errors lower: official run at 26 electrons, rs 1 (131,072 samples, about 8 hours on 4 cores), new entry branch.
3. rs 0.5 and 42 electrons at rs 1, the same way: `likeh.py` (true gain, 5 min), `start.py`, `newton.py --damp .03 --clip .05` without `--adapt` (with `--adapt .1` the damping fell to 0.001 and the training blew up at step 34).

At rs 5 and 10 the forecast (one-move curvature, all numbers free) is only 0.1 to 0.4. That kind of forecast is too low at rs 1, so check with `likeh.py` before believing it.
