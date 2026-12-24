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
| 12x16 | -0.7541 | -0.75767(39) | -0.7562 | -0.0039(4) |
| 8x32 | -0.7545 | -0.75797(24) | -0.7547 | -0.0031(5) |
| 16x32 | -0.7539 | -0.75754(50), short run | -0.7507 | -0.0028(3) |

Own sampling, energies per site. One number is fitted per cell; everything else comes from 6x16. The best multiple of the 6x16 coefficients relative to c0 changes little with size,
and the gain per site falls slowly, from 0.0042 at 128 sites to 0.0028 at 512. The folders `8x16`, `12x16`, `8x32` and `16x32` are packages for the official verifier.
