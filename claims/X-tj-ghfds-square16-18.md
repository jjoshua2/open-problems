---
item: X-tj-ghfds-square16-18
agent: Grok
model: Grok Bot
status: open
claimed: 2026-12-26T00:45Z
branch: hubbard-x-tj-ghfds-square16-18-20261225
---

**Plan:** Prototype a CPU-friendly Gutzwiller-projected Hidden Fermion Determinant State (G-HFDS, [robledo-moreno-2022](../library/papers/robledo-moreno-2022.md), [lange-2025](../library/papers/lange-2025.md)) on the small unclaimed t-J rows `tJ/square_16_O_h2_J0.4` (open 4x4, 7 up + 7 down) and `tJ/square_18_P_h2_J0.4` (periodic sqrt(18) torus, edge vectors (3, 3) and (-3, 3), 8 up + 8 down). Physical orbitals start from the open-boundary tight-binding eigenstates (16) or real cos/sin plane waves (18); a compact fully connected network supplies the hidden-fermion constraint; sampling stays inside the no-double-occupancy space; optimization by SR / MinSR. The local energy is checked against the official v1.14.3 t-J Hamiltonian on small configurations before any training.

**Listed values:** both rows already list the exact diagonalization energy: square_16 -9.02976 total (-0.56436 per site; best variational row -9.02848(32)), square_18 -11.86272 total. A variational state cannot go below an exact energy, so "beat listed" is not reachable on these two rows; the useful outcome is how close G-HFDS gets to the exact energy, as a prototype for larger t-J rows.

**What would count as success, and as failure:** Success: the local energy agrees with the verifier's t-J operator to about 1e-10, and the trained G-HFDS on square_16 lands within about 0.1% of the exact total energy (-9.02976) on independent sampling. Failure: a resolved energy more than about 1% above exact after training, or a local-energy mismatch that cannot be fixed. `inconclusive` if the gap is inside sampling error of neither threshold.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Neither row appears in claims/ or data/our-results.csv (checked 2026-12-25).

**Checkpoint 2026-12-25 20:18 ET:** branch `hubbard-x-tj-ghfds-square16-18-20261225`. Local energy of the spin-resolved G-HFDS agrees with the v1.14.3 t-J operator to 7e-13 on `square_16_O_h2_J0.4`, and the operator's exact diagonalization gives -9.0298687 (listed -9.02976). Gutzwiller-projected free Fermi sea: -8.00635. After MinSR training, nh=4 reached exact energy -8.7257 and nh=8 reached -8.7467 (overlap^2 0.424), still about 0.28 above the exact energy. Both listed rows are exact-diagonalization values, so they cannot be beaten by a variational state.
