---
title: Start neural training from subtracted RPA charge shells
state: mixed
models: HEG2D
formulas: finite-shell-jastrow-start, rpa-charge-jastrow-2d, one-coefficient-gaussian-charge
code: finite-shell-start
carries_to: Hubbard, J1J2
carry_tried: no
experiments: V-065, V-066, E-082, E-083, F-090, F-091
added: 2026-12-23, Claude
---

**The idea:** Give the network a start that already has the right long waves: RPA minus the charge supplied by the pair and displacement layers, plus a small constant or an edge condition.

**Where it stands:** After 24 steps it matches a start from fitted shells and is far ahead of plain RPA. It has not produced a lower final energy. Zero shells collapse. Continued training of the network without the map gave nothing once the map was added.

**Other problems** (our inference, not tested): Start from the long waves that weak-coupling theory or spin-wave theory gives, then train. Expect it to save training time and not to lower the final energy, as it did here.

**Not tried yet:** Longer training from all starts, including the edge rule (O-20). Sizes other than 26.
