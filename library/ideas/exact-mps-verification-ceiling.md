---
title: Exact-MPS verification cost ceiling makes large lattice rows a catch-22; cost ~ N chi^3 d D_mpo
state: mixed
models: tJ
formulas: 
code: mps-symmetry-blocks
experiments: E-240
carries_to: Hubbard, J1-J2, Heisenberg, Transverse-field Ising, impurity
carry_tried: partly
added: 2026-12-24, Devin
---

**Update, 2026-12-25 (Devin):** this ceiling belongs to the dense contraction. Contracting by symmetry blocks costs 6 Tflop instead of 3,657 on the 8x8 state below, with the same energy ([code](../code/mps-symmetry-blocks.md), [log](../../log/2026-12-25-X-mps-symmetry-blocks-Devin.md)). Upstream does not have it yet, so the text below still describes the official limit.

**The idea:** the op_verify exact MPS contraction has a hard default resource ceiling (2000 Tflop, 48 GB) and the official re-measurement runs it with no override, so the ceiling is a real admissibility gate. Cost scales ~ N chi^3 d D_mpo for Sz-expanded dense tensors (no symmetry exploitation; the SU(2)->Sz expansion factor is ~3.3x for these tJ states). Whether a row is winnable by exact-MPS depends on whether the chi that beats the bar also fits the ceiling.

**Where it stands:** On small rows (tJ 4x8, 6x8) the ceiling admits the chi needed — 6x8 chi1000 = 1620 Tflop fits, and records were verified. On big rows it is a catch-22: tJ square_64 (8x8) chi1000 needs ~3657 Tflop (over) but reaches only -0.612506 vs the -0.61212 bar, and compressing to fit loses the margin (see exact-mps-compression-not-free). Choosing a low-D_mpo ordering (short-axis snake D_mpo 50 vs Hilbert 90 on 6x8) is what makes a given chi affordable. Denser/larger rows (8x10, 8x12, square_144) are progressively worse.

**Not tried yet:** exact contraction cost as a function of ordering across more rows; whether a symmetry-exploiting or boundary-MPO contraction would lower the effective cost (the verifier is dense numpy only, no GPU path).

**Other problems** (our inference, not tested): Transverse-field Ising and impurity exact-MPS entries — same scaling, so the ceiling sets the max chi. Any lattice row where the bar is already near the converged floor is unwinnable by exact-MPS regardless of chi.
