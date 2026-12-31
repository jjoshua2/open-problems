# Two-body response on wide Hubbard cells

U = 8, 1/8 holes, periodic. Item `X-hubbard-wide-cells`. The state of N-04 (propagator backflow with a two-body response, trained on 6x16) moved to 8x16, 12x16, 8x32 and 16x32.
Code: `research/hubbard-response` and `research/hubbard-backflow` at commit `0bc001e9` (branch `claude-n04-spin-order-sum-20261223`), all scripts copied into one folder and built with `b.sh`
(also build `libloc.so` and `libresp.so` with `-DRT=double`).

    python transfer.py state-6x16.npz a8x16.npz 8 16 56 8            # orbitals and tables of the determinant, nothing trained
    python ffeats.py a8x16.npz runs/f8 16 11                         # samples for the response
    python ginit.py a8x16.npz runs/f8 "ch=NM,pos=True" 0.1 b8x16.npz state-6x16.npz      # the 6x16 coefficients times one fitted number
    python measure.py b8x16.npz 128 32 2 30 5

| cell | determinant alone | with the response | listed | gain of the fit, held out |
|---|---|---|---|---|
| 8x16 | -0.7549 | -0.75888(21); after 8 joint training steps -0.75908(20) | -0.7568 | -0.0042(2) |
| 8x24, stripes 6 apart | -0.7542(6), then -0.7532 on 3,072 samples | -0.75741(45) | -0.7546 | -0.0041(3) |
| 12x16 | -0.7541 | -0.75767(39) | -0.7562 | -0.0039(4) |
| 8x32 | -0.7545 | -0.75797(24) | -0.7547 | -0.0031(5) |
| 16x32 | -0.7539 | -0.75754(50), short run | -0.7507 | -0.0028(3) |

8x24 has room for four stripes 6 apart, three quarters filled, with 24, 20, 20, 20 and 24 electrons at momenta 0 to 4: `transfer.py ... 8 24 84 6 "[-.1,-.0184,-.4763,-.0549,.0086,-.55,.0001]"`, then `recl.py` stretches the response coefficients to the new period and `ginit.py` fits the one number.

Own sampling, energies per site. One number is fitted per cell; everything else comes from 6x16. The best multiple of the 6x16 coefficients relative to c0 changes little with size,
and the gain per site falls slowly, from 0.0042 at 128 sites to 0.0028 at 512. The folders `8x16`, `12x16`, `8x32` and `16x32` are packages for the official verifier.

## 16x16 with t' = -0.1

Listed -0.73700. Stripes 8 apart, one hole per site along each. `16x16_t12_-0.1` is the package, with the faster host of 6bb8bec (branch `claude-n04-spin-order-sum-20261223`). Files of `diagonal-hop` on top, `T2=-0.1`:

    python3 transfer.py state-6x16.npz a816.npz 8 16 56 8 "[-.1,-.0184,-.4763,-.0549,.0086,-.5519,.0001,-.0089,.0304,.7101]"
    python3 ptrain.py --out runs/q816 --init a816.npz --mix 1 --chains 128 --per 32 --thin 2 --burn 150 --steps 20 --lr 0.03 --shift 0.02      # 0.1 is too fast
    python3 transfer.py runs/q816_avg.npz b1616.npz 16 16 112 8 "[-.1, ...]"
    python3 ffeats.py b1616.npz runs/f1616 5 61; python3 ginit2.py b1616.npz runs/f1616 x 0.1 r1616.npz state-6x16.npz

Own sampling, per site: 8x16 untrained -0.7400(4), trained about -0.7410; 16x16 determinant -0.7406, with the 6x16 response times one fitted number -0.74422(35). Gain on held-out chains 0.0033(4).
