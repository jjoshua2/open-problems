# Averaging a finished Hubbard state over the lattice

`P psi(x) = sum_g chi_g s_g(x) psi(g x)`: g runs over shifts and rotations of the cell, `s_g` is the sign of putting the moved electrons back in order, `chi_g` is +1, or -1 for the x-y swap of a d-wave paired state.
The idea is from Viteritti et al., [arXiv 2604.21978](https://arxiv.org/abs/2604.21978). Research only: no leaderboard entry comes out of this yet.

Own sampling, energies per site, periodic cells:

| cell | state | group | gain |
|---|---|---|---|
| 8x8, 28+28, U = 8 | stripe start with d-wave pairs, 50 training steps, no response | 8 shifts, odd swap | 0.0016(2), of which the swap 0.0015(2) |
| 8x8, 28+28, U = 8, t' = -0.2 | half-filled stripes 4 apart with pairs, response fitted for the average | 4 shifts, odd swap | 0.0025: -0.7468(3) against -0.7447 held out for the best response without averaging |
| 12x12, 60+60, U = 6 | stripes 6 apart with response, the state of `submit-hubbard-12x12-120-u6-...` | 6 shifts | 0.0007(2) |
| 10x10, 40+40, U = 4 | checkerboard moments with pairs and response | odd swap | 0.0001 |
| 8x8, 25+25, U = 4 | closed shell | 8 elements | 0.00007(2) |

- **The two-body response adds to it.** `P psi0 (c0 + c.f)` is linear in c, so the same fit works on averaged features.
- **It misses two listed values.** 8x8 at t' = -0.2 reaches -0.7471(3) with a second fit against -0.75058 (it was -0.7354(21) before; the better start is stripes 4 apart). 10x10 reaches -1.1122(1) with two fits, 70 more training steps tried and partners up to distance two, against -1.112605.
- **Scoring costs one state per group element.** The plain 12x12 state took 3.9 h for 32,768 samples on 4 cores, so six shifts need about a day (our estimate). Use it on small cells.
- **Training through the sum did not help our tables** (`symtrain.py`, 8x8, 28+28, U = 8, t' = -0.2, 53 steps, 8 group elements). The averaged energy went from -0.7429(5) to -0.7437(2) during training and -0.7429(3) on fresh samples. With the response fitted on top it is -0.7461(4) held out, against -0.7477(4) for the state averaged only at the end. In print a large network gained 0.0044 this way against 0.0019 for averaging afterwards (Loehr and Clark, [arXiv 2612.27931](https://arxiv.org/abs/2612.27931)). Likely reason, not tested: our 1,337 parameters have no freedom left to use.

Copy these files over `research/hubbard-backflow` and `research/hubbard-paired-response` (this `prf.cpp` adds `wval`), with `fit.py` and `lfit.py` of `research/hubbard-response` (branch `claude-n04-spin-order-sum-20261223`; drop the `resp` import), then `bash build.sh hubbf pbf tbf cbf ppf prf`.

    python3 amp.py state.npz 128 3 3 5 1                                  # overlaps with the moved copies; near 1: nothing to gain
    python3 proj.py state.npz 128 4 3 5 ty:1:6,swap- 1                    # energy before and after, every subgroup
    python3 projfit.py collect psi0.npz f.npz 256 8 3 8 1 swap-,ty:1:4    # features of the averaged state from samples of psi0
    python3 projfit.py fit f.npz ...                                      # held-out energies
    python3 projfit.py save psi0.npz out.npz 0.2 all f.npz ...
    python3 projfit.py collect2 out.npz g.npz 256 20 3 8 1 swap-,ty:1:4   # second fit, on samples of the full state
    python3 symtrain.py --init psi0.npz --out new --group swap-,ty:1:4     # training through the sum; --gradcheck tests the derivative
    python3 pack.py out.npz folder swap-                                  # verifier package
    python3 pktest.py out.npz folder swap-                                # against the engine, local energy by explicit hops

`proj.py` moves each sample of |psi|^2 by a random g and weights it by |P psi|^2 / (|G| sum_g |psi(g x)|^2), which never exceeds 1.
