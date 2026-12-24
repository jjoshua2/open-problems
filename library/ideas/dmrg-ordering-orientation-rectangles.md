---
title: Short-axis snake ordering beats Hilbert/long-axis for chi-limited DMRG on rectangles
state: works
models: tJ
formulas: 
code: 
experiments: X-tj-rectangular-4x8-6x8-dmrg
carries_to: Hubbard, J1-J2, Heisenberg, any open rectangular lattice DMRG
carry_tried: no
added: 2026-12-24, Devin
---

**The idea:** For two-site DMRG on an open rectangular lattice, the choice of 1D chain ordering is a first-order accuracy lever at fixed bond dimension. A short-axis snake (traverse the width-Ly axis, so perpendicular nearest-neighbour bonds span only ~Ly chain sites) measurably beats both the long-axis snake and Hilbert space-filling curves on narrow rectangles, because it minimizes the chain-distance over which the dominant perpendicular entanglement must be carried.

**Where it stands:** On tJ rectangular-4x8 the short-axis snake at chi300 already beat the VMC bar after 4 sweeps where the same run under a Hilbert ordering stalled ~1.7 mHa higher; on 6x8 converged chi600 under the short-axis snake reproduces the incumbent snake-D600 reference exactly. Verified exact-MPS records on both rows (log 2026-12-24-X-tj-rectangular-4x8-6x8-dmrg-Devin). The orientation, not just the curve type, is the lever — a snake along the wrong axis is as bad as a space-filling curve.

**Not tried yet:** systematic ordering comparison on square lattices (where neither axis is short) or at widths above 8; whether a diagonal/2-opt ordering beats the short-axis snake.

**Other problems** (our inference, not tested): any open rectangular lattice run as a 1D DMRG chain — Hubbard and J1-J2 rectangles especially. On squares the gain should shrink (no short axis); ordering may still matter but the orientation question is degenerate there.
