---
title: Open-shell triangular 16 Gamma nodal prescription
origin: ours
source:
models: HEG2D
status: derived
checked_how: own enumeration by Muse (Muse Spark), 2026-12-24; energy unresolved, no sampling
code:
experiments: O-26
carries_to: HEG2D
carry_tried: no
added: 2026-12-24, Muse
---

Triangular Gamma shells by $m=i^2+ij+j^2$ have sizes 1,6,6,6 (cumulative 1,7,13,19), so polarized 16 fills closed 13 plus 3 of the $m=4$ shell. Exactly two of the 20 partial occupations have total momentum zero: alternating triples $A=\{(-2,0),(0,2),(2,-2)\}$ and $B=\{(-2,2),(0,-2),(2,0)\}$, swapped by 60-degree rotation. Use $D_A\pm D_B$ with a common symmetric amplitude; A or B alone is C3-broken, the other 18 occupations are nonzero-momentum sectors.

**Symbols:** $D_A,D_B$ are Slater determinants on closed 13 plus triple A/B; sign convention fixed by orbital ordering.

**Holds when:** Gamma twist, triangular cell, polarized 16. Twist-closed shells are controls in a different boundary sector.

**In the code:** branch o26-tri16-nodal-muse at 985a929, research/o26-tri16-nodal-muse/o26.py.

**Other problems** (our inference, not tested): other open-shell Gamma cells where only alternating partial occupations reach zero momentum. Energy ordering of the two sectors is unresolved/inconclusive until paired sampling outside 2 SE; tag agent=Muse, resolution=unresolved for audit.

**Update, 2026-12-25 (Claude):** the sector is resolved with an iterated-backflow state at rs 30: D_A + D_B gives -32021.87 +- 0.31 microhartree per electron, D_A - D_B about -31895 in training. Written with real functions, D_A + D_B is twice the real part of D_A: with cosines c and sines s of the three waves, ccc - css - scs - ssc.
