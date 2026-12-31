# Sums of squares in momentum space for other magnets

Question: does the method that cut the gaps of the square J1-J2 magnet from about 7% to 2% (`../squares`) also beat the
registered floors on the triangular, honeycomb, Shastry-Sutherland, kagome, pyrochlore and shuriken lattices?
Energies are per site, H = sum J S_a.S_b with S = sigma/2. Work of 2026-12-24, 21:26 to 23:15 UTC, about half a core.

## Answer

Not so far: no floor found here beats a registered one. Two listed cells come within 0.2 to 0.3%: triangular J2 = 1/8 on 100 sites
(proved -0.5359550, registered -0.53498) and pyrochlore on 48 sites (solver value -0.53213, registered -0.5303575). The registered
floors of these lattices are already at 3 to 6%, which is where this method ends with the operators that fit here (all pairs,
three-spin operators around a bond, small groups of four, ground-state conditions). On the square lattice they were at 7%.
For the kagome, shuriken and honeycomb lattices the entropy method (`../entropy`) is far ahead. The pyrochlore is not settled,
see "Unchecked".

## Proved floors (none is an improvement)

| cell | sites | registered floor | proved here | best energy | gap here | gap before |
|---|---|---|---|---|---|---|
| triangular J2 = 1/8, 10x10 | 100 | -0.53498 | -0.5359550 | -0.510721 | 4.94% | 4.75% |
| honeycomb J1, 7x7 | 98 | none; entropy method -0.5539602 | -0.5692538 | -0.545967 | 4.27% | 1.46% (entropy) |

The honeycomb certificate has limited range: the same coefficients serve every larger cell once Z(k) is checked on its momenta.

## Survey (solver values, not proofs)

Runs marked * had only 300 to 600 steps, the others 1150 (250, 400 and 500 at penalties 0.03, 0.01 and 0.003). On 32 pyrochlore sites
600 steps left the value 0.005 too low. So values marked * may be too low by up to about 1% and do not settle these cells.
Limited range means one certificate for all larger cells.

| cell | sites | exact or best energy | value | gap | registered gap on the listed cells |
|---|---|---|---|---|---|
| triangular J1 | 36 | -0.5603734 exact | -0.57566 | 2.7% | 3.3 to 3.6% |
| triangular J1, limited range * | 144 | -0.5514765 | -0.5844 to -0.5820 | 5.8% | 3.6% |
| triangular J2 = 1/8 * | 100 | -0.510721 | -0.53594 | 4.9% | 4.75% |
| honeycomb J1, limited range | 98 | -0.545967 | -0.56925 | 4.3% | none (entropy 1.5%) |
| kagome | 36 | -0.4383765 exact | about -0.453, not converged | 3.3% | 2.8 to 3.2% |
| shuriken | 24 | -0.4483291 exact | -0.4630 to -0.4618 | 3.0 to 3.3% | 4.4% (entropy 2.2 to 2.5%) |
| Shastry-Sutherland J = 0.7 | 36 | -0.3885784 exact | -0.4064 to -0.4059 | 4.5% | 5.5 to 6.2% |
| Shastry-Sutherland J = 0.7, limited range * | 144 | -0.3835935 | -0.4169 | 8.7% | 6.2% |
| pyrochlore | 32 | -0.5168588 exact | -0.5348 to -0.5339 | 3.4% | |
| pyrochlore * | 48 | -0.5028 | -0.53213 | 5.8% | 5.5% |
| pyrochlore * | 108 | -0.48923 | -0.535 to -0.525 after 300 steps | 7 to 9% | 8.4% |

Two numbers are the two estimates of the solver; a single one is a certificate that is feasible to solver accuracy. Small cells
flatter the method: they close on themselves after a few steps, so that few operators see all of them.

## Which operators matter

Not settled: the comparison had 400 to 600 steps, and the error that leaves is as large as the differences.

| cell | operators | polished value |
|---|---|---|
| Shastry-Sutherland 36, J = 0.7 | pairs, connected triples, two dimers (spin 1) | -0.407796 |
| | without the four-spin operators | -0.408508 |
| | with (S_a.S_b)(S_c.S_d) on two dimers as well | -0.407663 |
| triangular 36, J1 | pairs, triples with a bond, connected groups of four | -0.582080 (1150 steps: -0.575655) |
| | without the four-spin operators | -0.586230 |
| pyrochlore 32 | pairs, connected triples, tetrahedra | -0.539540 (1150 steps: about -0.5343) |
| | groups of four up to squared distance 6 | -0.536895 |
| | with (S_a.S_b)(S_c.S_d) on tetrahedra as well | -0.539238 |

For Shastry-Sutherland the operators made of whole dimers change little (0.0007). On the honeycomb lattice pairs up to distance 4
instead of sqrt(7) change 0.0003.

## The proof, step by step (`proof.py`)

The relaxation is that of `../squares/README.md` (steps 1 to 5): moments of matchings, Gram blocks in momentum space,
ground-state blocks, stationarity.

1. `words.cpp` expands each Gram entry, each commutator and the energy into moments, in integers.
2. Every moment has size at most 1 (up to three pairs) or 28 (four pairs), step 1 of `../squares/README.md`.
3. The certificate is a list of real-space coefficients v(a, b, d), one per class of entries <O_a' T_d O_b> under point group and
   exchange, one row for the identity, and multipliers of the equalities. `remainder` computes energy minus certificate for every
   moment. The coefficient of 1 is the value; every other coefficient costs its size times the largest size of that moment.
   The number of operations in each sum bounds its rounding error, which is paid as well.
4. `negative_part` compares Z(k) = sum over d of v(d) e^(ikd), at every momentum k of the cell, with C C' from a Cholesky factor
   of Z(k) + lift. The norm of the difference, the rounding error of C C' and that of the sum over d bound the most negative
   eigenvalue by a number m.
5. The floor is value - remainder - rounding - m times the trace of the Gram block, bounded by its diagonal entries (`traces`).
   It is printed rounded down.
6. If the certificate has limited range (`far`), entries whose sites reach further apart have coefficient zero. All products that
   are left have the same algebra on each cell whose shortest period exceeds sqrt(far) plus a bond length, which `check_ranges`
   checks. Only step 4 then depends on the cell.

The result is double precision with an allowance for every rounding error, not exact arithmetic.

## Replay

    python3 certify.py prove honeycomb_0              seconds
    python3 certify.py prove triangular_100_0.125     about 3 minutes, 1.1 GB
    python3 certify.py search NAME                    looks for a certificate again; names in cases.py
    python3 survey.py ...                             solver values; arguments in logs/operators.log and logs/survey*.log
    python3 check_exact.py 'pyrochlore((2,2,1),((2,2,0),(2,0,2),(4,0,0)))' 'pairs=99,triples=8,hang=3,fours=2,chiral=6,local=99,odd=6' 1

## What failed, and why

- **One certificate for all larger cells** was too weak at the range that fits here: triangular J1 with entries up to distance 4,
  pyrochlore with squared distance up to 16 (bond 2; about -0.565, registered -0.5303575), Shastry-Sutherland with squared distance
  up to 18. All three had at most 600 steps. Exact diagonalisation of a cluster contains every operator on it, short-range
  squares only a small part, so the registered cluster floors are hard to beat this way.
- **Two mistakes in the classes of Gram entries** kept the projections from converging, and are fixed. Entries that vanish by
  symmetry were kept with an arbitrary sign. Operators that a half period carries to plus or minus themselves (pairs at half the
  period of an even cell) were not recognised, so that equal entries were counted as different.

## Solver findings (also useful for the square lattice)

- **Enough steps matter more than the penalty.** 32 pyrochlore sites, same operators: estimates -0.5348 and -0.5339 after 1150 steps,
  -0.5383 and -0.5356 after 600. Single or double precision in the Anderson acceleration makes no difference (-0.5380 and -0.5355).
- Polishing (alternating projections onto exact energy matching and positive matrices) needs Anderson acceleration: 30 to 40 steps
  then give a floor equal to the value; without it the floor was still 0.007 lower after 350 steps.
- Expanding one Gram entry per symmetry class instead of all cuts the set-up from minutes to seconds.
- Single-precision eigenvalue splitting in the main loop is about 1.5 times faster.
- End the main loop with a small penalty. Polishing starts from the dual side and loses more the larger the dual residual is.
  Triangular, 100 sites: from residual 3e-4 (450 steps at penalty 0.001) it ended at -0.53594; from 4e-3 (480 steps, penalty 0.03
  falling to 0.003, double precision, estimates -0.5354 and -0.5338) at -0.53706.

## Checked against exact ground states (`check_exact.py`)

Energy from moments, stationarity, positivity of all blocks, adjoint maps. With the final code: pyrochlore 16 (cube, energy -0.550567772016). With earlier versions:
triangular 16 and 12 tilted (J2 = 1/8), kagome 12, honeycomb 12 (J2 = 0.2), shuriken 6 and 12.

## Unchecked

- The limited-range mode was not compared with an exact state (its cells are too large); only its maps were tested.
- Pyrochlore 48, 64, 96 and 108 with 1150 steps. 48 sites ended only 0.0018 below the registered floor after 600 steps, so this is
  the first thing to try: `python3 certify.py search pyrochlore_48` (now set to 1150 steps, about 12 minutes), then `prove`.
  `certificates/pyrochlore_48.npz` is the certificate after 600 steps (-0.53213); it was not run through the checker.
- Triangular cells above 100 sites with all pairs, Shastry-Sutherland J = 0.8 and honeycomb J2 = 0.2 were not run.
- The operator algebra on the Shastry-Sutherland lattice was not compared with an exact state; the values for it are solver values.
- The exact checks marked "earlier versions" were not repeated after the last change of the classes of entries, which concerns
  cells with an even period.
