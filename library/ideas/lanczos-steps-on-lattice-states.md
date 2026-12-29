---
title: Lanczos steps to repair what the trial state misses
state: mixed
models: Hubbard, tJ
formulas: hopping-exchange-krylov-basis
code: tj-krylov-basis-state
carries_to: J1J2, Heisenberg, HEG2D
carry_tried: partly
experiments: E-131, E-133, E-134, E-346, F-242, E-496, F-154, E-351
added: 2026-12-23, Claude
---

**The idea:** apply $1+\alpha H$ (or two steps) to a good trial state. The Hamiltonian adds the missing correlation, signs included.

**Where it stands:** on 3x3 the first step removes 40 percent of the energy gap and each later one about a quarter of what is left, but steps never leave the symmetry sector of the start: from a wrong sector the energy looks better while the overlap with the ground state stays exactly zero. So the starting state must have the right symmetry. It works well on t-J, see [the split version](split-hopping-and-exchange-steps.md).

**Other problems.** For J1-J2 and Heisenberg see the transfer tests below. In the continuum the same step makes the squared Hamiltonian diverge at contacts and nodes, so use a small bounded step instead of a full one.

## Changes

2026-12-26, Codex. The [periodic 3×3 proof](../../research/hubbard-shell-sectors/PROOF.md) identifies the sector at four electrons. The lowest singlet and triplet cross near U/t = 3.742697469. At U = 8 the odd seed cuts the eight-step error to 0.0000006104 per site. Separate the even-sector floor of 0.00432584 from the old finite-step error of 0.02627. On 6×32 [N-05](../../log/2026-12-23-N-05-MUSE.md) screened one step on the earlier #178 host. The cost of full scoring is still open.

2026-12-29, Codex. For J1-J2 compare [periodic square gains](../../log/2026-12-24-X-square-j1j2-second-order-CLAUDE.md), [the 10×10 miss at J2=0.1](../../log/2026-12-28-X-j1j2-square100-lowj2-approved-MUSE.md) and [the signed polynomial and mixing tests](../../log/2026-12-28-X-sq196-acceptance-Codex.md). The last test changes both the polynomial and the sampler. For Heisenberg see [two research pairs with tail warnings](../../log/2026-12-28-X-spin-burn-verified-Codex.md). Keep the parent, coupling and evidence separate.
