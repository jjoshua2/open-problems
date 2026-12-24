# Proved upper bounds for 2D magnets from strips joined by gates

Trial states for infinite lattices: identical infinite matrix-product strips, joined across every seam by small orthogonal gates.
Energies are per site, S.S units, J = 1.

| lattice | bound | status |
|---|---|---|
| kagome | **e_0 <= -0.43394** | proved by `kagome/run.py` in about 7 minutes on one core (0.9 GB) |
| square | about -0.6670 (8 rows, 512 states) | floating point only, not proved |

The last run of the program gave -0.433971 with an error allowance of 3e-7 (437 s, 0.85 GB).

For comparison (24 December 2026, Left to Solve): kagome mark -0.4332, best waiting claim we found -0.433871 (#296279). Square mark -0.668047, best
waiting claims about -0.66682. The square result would beat those claims but not the mark, so it was not turned into a proof.

## Files

* `kagome/`: the Left to Solve submission. `README.md` there holds the proof.
* `search/`: how its 45 couplings and 64 gate numbers were found. `su2.py` strip engine with full spin symmetry, `net.py` light cones
  of any gate circuit and the fit of the edge couplings, `loop3.py` the self-consistent loop, `cert.py` the proof code, `build.py`
  writes `run.py`, `full.py` growth from nothing, `indep.py` compares the proof code with the older Sz-only code (`u1.py`, `dens.py`).
  `kagome_couplings.pkl` holds the fitted numbers. These are working scripts with paths of the machine they ran on.
* `square/`: the square-lattice search (Sz-conserving), with its couplings `M8.pkl`.

## What mattered

1. Spin symmetry. 480 multiplets stand for about 1800 states, and the proof needs a minute.
2. The 24-site period can close on a bond with whole or half-integer spin. Whole is better by 0.001 at 350 states. Most random starts of an
   Sz-only search show one of these two families and never change.
3. Imaginary-time steps instead of the lowest vector of the local problem. The latter let the energy drift up by 0.0001 to 0.0003.
4. Self-consistent edge couplings. Fifteen or so operators per bond are as good as 213 (within 1e-6).
5. A second gate layer, five spins around each hexagon side of the seam: 0.00003 to 0.0001.

## What did not

Strips of 5 or 6 rows (-0.4324 and -0.4315 at about 1050 states, against -0.4337 for 4 rows, before relaxation), three-spin gates on the triangles next to
the seam (no gain), gates that break spin symmetry on the square lattice (no gain).
