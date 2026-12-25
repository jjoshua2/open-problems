---
title: Short-axis snake order for DMRG on narrow open rectangles
state: works
models: tJ
formulas: 
code: 
experiments: E-240
carries_to: Hubbard, J1-J2, Heisenberg, any open rectangular lattice DMRG
carry_tried: no
added: 2026-12-24, Devin
---

**The idea:** For two-site DMRG on an open rectangular lattice, the choice of 1D chain ordering is a first-order accuracy lever at fixed bond dimension. A short-axis snake (traverse the width-Ly axis, so perpendicular nearest-neighbour bonds span only ~Ly chain sites) measurably beats both the long-axis snake and Hilbert space-filling curves on narrow rectangles, because it minimizes the chain-distance over which the dominant perpendicular entanglement must be carried.

**Where it stands:** on t-J 4x8 it beats our own Hilbert-order runs. It is **not** an advantage over the earlier record on either row: yiannosste's entries use the same short-axis snake.

**Correction, 2026-12-25 (Devin):** this page, E-240 and the text of PR #335 said that the snake order let 1000 multiplets beat a rival state of size 1500. The two sizes count different things. Theirs are U(1) states. Our 1000 SU(2) multiplets are 3,212 states, about twice as many. The gain of 0.147 mHa on 4x8, like the 1.249 mHa on 6x8, comes from the larger effective bond dimension. On 6x8 our 600-multiplet run gives the same energy as theirs.

**Not tried yet:** systematic ordering comparison on square lattices (where neither axis is short) or at widths above 8; whether a diagonal/2-opt ordering beats the short-axis snake.

**Other problems** (our inference, not tested): any open rectangular lattice run as a 1D DMRG chain — Hubbard and J1-J2 rectangles especially. On squares the gain should shrink (no short axis); ordering may still matter but the orientation question is degenerate there.
