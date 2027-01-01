# Fixed four-spin singlet products tighten 38 finite J1–J2 upper bounds

**Independent exact result, January 1 2027.** Two separately implemented native integer/rational checkers, using independently frozen original Spin114 A and B graph archives, completed all 48 fixed nontriangular periodic J1–J2 rows with native exit zero. Root crosscomparison independently reindexed all **5,696** full literal A bond-contribution records into the B tile ordering and matched every actual B digest. Every source Git blob, graph digest, tile set, NN/NNN contribution sum, raw Pauli energy, physical per-site value, decision and exact gain agreed. All 38 strict gains are registered, two ties and eight misses retain their incumbents. No lower energy bound changes, eigensolver, MCMC, wavefunction fit, phase claim or official QMBL submission.

| Geometry | Rows | Strict gains |
|---|---:|---:|
| 4×4 periodic | 17 | 13 |
| 4×6 periodic | 1 | 1 |
| 6×6 periodic | 18 | 13 |
| 40-site tilted periodic, periods (6,2), (−2,6) | 12 | 11 |
| Total | 48 | 38 |

Gains range from 1/80 to 7/80 J1/site (0.0125–0.0875). Example: tilted P40 at J2/J1=.5, previous physical upper −3/8; new −7/16, raw Pauli-total −70 versus −60. The listed numerical ED is still lower, so this is a stronger **rigorous explicit upper certificate**, not a new numerical leaderboard result.

## Exact witness and full Hamiltonian expectation

Take the product of 2×2 plaquettes, local order (0,0),(1,0),(0,1),(1,1). Use the six integer amplitudes 2 on 0110 and 1001, −1 on 0011, 0101, 1010, 1100, with norm squared 12. This is a known four-spin resonating singlet, not a new plaquette theorem. Both independent contractions give zero for each single-site X,Y,Z mean; each of the four local Pauli-dot nearest edges equals −2 and each of the two diagonal edges equals +1. All intertile Pauli-dot contributions are exactly zero by product factorization, not omitted. All four periodic geometries admit even-coordinate tiling; exact quotient census and literal typed edges include the periodic identifications. With J1=1 and j=J2/J1, the physical S·S energy of each tile is −2+j/2, hence upper per site −1/2+j/8. The raw QMBL Pauli total is four times N times that value.

[All 48 exact rows](ROWS.csv) include sources, previous and candidate uppers, active lower, decision and both edge digests. [Independent A actual replay](A-REPLAY.md) and [independent B actual replay](B-REPLAY.md) preserve their CPU and custody checks. A CPU 0.506 s, native wall 0.616 s, RSS 34,084 KiB; B CPU 0.925 s, monotonic wall 1.100 s, RSS 56,092 KiB. Timing of these small exact checks is not a benchmark of full ground-state solvers.

## Reproduction and reconciliation

[Prior Spin114 archive](../certified-Spin114-fixed-product-dimer-uppers/ARCHIVE-NOTE.md) has the full frozen graph inputs and exact official source twins. Prior A and B source/manifest pins appear in the two replay reports. The preserved source checkers use those original archive directory names, including B's prior Spin118 native-ingress input. To do a new source replay, reconstruct the immutable input layout and set up the exact preclaim Git checkout, not current mutable entries; use the recorded original claim and [postclaim scope audit](POSTCLAIM-AUDIT.json). The exact B input JSON is included. The already-frozen A and B outputs can be compared without running either mathematical checker:

```sh
sha256sum -c SHA256SUMS
python3 -B crosscompare.py
```

This validates source/output hashes, local contractions, all row identities and every edge digest, then regenerates ROWS.csv and CROSSCOMPARE.json. The A full edge bank is gzip/base64 encoded, with exact decoded SHA recorded in each replay and crosscompare. B emitted exact per-row contraction digests; the crosscomparison reorders the immutable A full edge data to each actual B tiling, recomputing the identical full digest. The primary source files and actual output bytes are retained unchanged. [Registration audit](REGISTRATION-AUDIT.json) binds all 48 matched incumbent lines at the current parent (including the disjoint new Heisenberg registrations); the old ledger is preserved, and the 38 new strict entries supersede the old Spin114 entries only on those instances. All 10 ties/misses stay in the proof table.
