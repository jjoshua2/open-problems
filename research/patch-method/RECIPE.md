# Forecast recipe, fixed before any patch larger than 6x6 was run

Written 2026-12-24. Only 4x4, 4x2 and one 6x6 patch (J2 = 0) had been run, to check the code against exact diagonalization.

**Patches.** Open L x L and L x (L-2) rectangles, L even. All their sub-rectangles are subtracted, so nothing counts twice. That sum collapses to

    e(L) = [E(L,L) - 2 E(L,L-2) + E(L-2,L-2)] / 4

per site of the infinite lattice. Edge and corner energies cancel. Steps of two avoid patches with an odd number of spins.

**Energies** come from spin-symmetric DMRG, taken to zero discarded weight (`patches.py`).

**Forecast.** Let c be e(L) - x/(L-1)^3 fitted through the two largest sizes, the law for a magnet with long-range order.
- Ordered magnets (square lattice, J2 = 0 to 0.5): the forecast is c. Error: half of |c - e(L_max)|, plus the DMRG error.
- Gapped magnets (Shastry-Sutherland, J = 0.7): the forecast is e(L_max). Error: |e(L_max) - e(L_max - 2)|, plus the DMRG error.

**Tests.**
1. J2 = 0, square lattice. The exact energy is -0.669437 per site (known to me). This is the magnet M asked for.
2. J2 = 0.2 and 0.5, against our targets for large periodic cells, moved to infinite size with their own size law.
3. Shastry-Sutherland, J = 0.7. No target exists. Known to me: our 16x16 state at -0.38608(4), an upper limit for that cell.

**The method beats our targets if** the error in test 1 is below 0.0002 per site, the usual error of a J1-J2 target, and test 2 agrees within the combined errors.
Test 1 counts as failed if the forecast misses by more than 0.0005, or by more than twice its own error.
