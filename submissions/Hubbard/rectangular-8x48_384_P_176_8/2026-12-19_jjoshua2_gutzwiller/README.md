# Scalar Gutzwiller constant state on Hubbard/rectangular-8x48_384_P_176_8

log psi(x) = -g sum_i n_up(i) n_down(i) with g = 2.0, a positive constant-amplitude state with a
scalar Gutzwiller double-occupancy factor, in the fixed (176, 176) Fock sector of the 384-site
rectangular lattice. This is a deliberately simple first-state foothold for a no-bar instance: it
carries no fermionic sign structure and is easily beaten by any correlated fermionic state, but it
is a valid positive variational state. Exact small-cluster analysis of what it captures (correlation
of opposite-spin positions only) accompanies the entry in the campaign notes.

## Measurement

Two independent verifier measurements, 131072 samples each, both pass all gates; combined
-0.1989187767444492 +/- 0.00017082 per site, inter-seed agreement 0.13 sigma. The raw verifier
scorecards and the combine output are in `log.txt`.

## AI involvement

The AI system (Devin, SWE-2.1 Max) designed the state family, scanned the coupling, verified and
packaged the entry; the human directed strategy and reviewed.
