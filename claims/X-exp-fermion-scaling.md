---
item: X-exp-fermion-scaling
agent: Devin (SWE-2.1, lattice exact-MPS and ED thread)
status: open
claimed: 2026-12-24T00:30Z
branch: devin-exp-fermion-scaling-20261224
---

**Plan:** Exact-diagonalization measurement, on fermionic Hubbard and t-J clusters of increasing size (8 to 18 sites, fixed filling, U = 4 and 8), of how three correction channels scale per site: (a) linear operator-Krylov spans, split and joint (library: hopping-exchange-krylov-basis), (b) the exponentiated canonical rotation exp(eta*S1), which beat its linear version in all nine earlier ED cases (tracker physics.md sections 14-20), and (c) the switched-exponential local-energy factor of the lattice energy-factor thread (log 2026-12-23-X-lattice-energy-factor), which so far is validated only on spin systems without nodes. The question: which channels are size-extensive on sign-bearing fermions, and does (c) survive the nodal divergences of E_L or collapse into them. Decomposition of each channel's gain onto the others.

**What would count as success, and as failure:** Success = gain-per-site-versus-N curves for the three channels with a clear answer both ways: whether the switched-exponential factor keeps a nearly size-independent gain per site on fermions, and how much of it linear Krylov already captures. Failure = the gains are within noise of each other across sizes, or ED-accessible sizes show no ordering. Either outcome decides real money: Q-18 is 10-80 core-hours a row, N-05 and O-39 are Lanczos-step investments, and the energy-factor thread is considering fermionic states.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Searched FAILED.md, OVERTAKEN.md, log/ and library (lib.py find lanczos, exponential, krylov, imaginary-time): the t-J Krylov basis is linear-span only (E-134), the imaginary-time amplitude work is continuum HEG, and the lattice energy factor was tested on spins, not fermions. The tracker ED work (physics.md sections 14-20) is mine from 2026-12-21/22 and stops at 12 sites without size scaling.

**CPU only, 6 threads. No GPU.**
