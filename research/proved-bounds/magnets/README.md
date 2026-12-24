# Lower bounds for frustrated magnets from one cluster

H = sum J_ij S_i.S_j, spin 1/2. Let h be an operator on a finite cluster whose average over all translations and point
operations of the lattice equals H per site. Then E0 / N >= lowest eigenvalue of h, on the infinite lattice and on
every periodic cell where the cluster and its neighbours do not overlap themselves. This is Anderson's 1951 bound; the cluster size sets its
quality, and so does the freedom in h:

1. Weight can move between bonds of the cluster that the lattice symmetry makes equivalent.
2. Terms that average to zero can be added: two-spin terms, and four-spin terms (S.S)(S.S) as permutations.
3. A commutator [H, A] has zero average in every eigenstate of H, so it can be added too. Here A = P_xy P_yz - P_yz P_xy.

Points 1 and 2 are the dual of the marginal-problem relaxations. Point 3 is the dual of the equations of motion used in bootstrap work.

- `optimize.py` maximises the lowest eigenvalue over these weights (bundle method, floating point).
- `certify.py` rounds the weights to fractions.
- `proof.py` proves the result with integers: the averaging identity on the infinite lattice and on each listed cell, then
  h - bound > 0 in every symmetry sector as R R' plus a diagonally dominant remainder, both exact. Floating point only proposes R.
- `search.py` runs all three on a named cluster.

Every multiplet has a member with S^z = 0 (or 1/2), so only that sector is checked.

    python3 search.py k12 7 40 6x6 8x8          # find
    python3 proof.py certificates/k12_r7.json   # check

Needs numpy, scipy and g++.

`cells.py` lists the periodic cells of every certificate. `check_average.py` tests the averaging step in a second way: on a
20-site ring, exact diagonalisation gives <h> = E0 / N to 13 digits.

E0 is a concave function of a coupling, because H is linear in it. So between two couplings with proved floors, the straight line
between the floors is a floor too. This covers the square J1-J2 couplings that have no certificate of their own.

Earlier work to compare with: kagome -0.47519361 from a 29-site Anderson bound (arXiv:2602.12998, appendix D); square J1-J2 on
10x10 from semidefinite programs, solver values rather than exact certificates, for example -0.510813 at J2 = 0.5
(arXiv:2604.01555, table 12), which is higher than the 4x4 patch gives here. We found no published floor for shuriken, and
only Anderson bounds (Sindermann, thesis, 2004) for Shastry-Sutherland.
