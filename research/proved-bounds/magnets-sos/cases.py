"""What is searched and proved: one entry per lattice, coupling and cell.

cell: where the operator products are expanded; options: operator set, see lattices.operators. With `far` the certificate
holds for every larger cell, and `search` and `fine` list the cells whose momenta the solver uses, first and at the end;
without it, for this cell only. cells: the listed cells, with the floor registered before and the best known energy.
plan: penalties and iterations; polish: steps at the end."""

FLAT, TILTED = ((1, 0), (0, 1)), ((1, 1), (0, 1))
HONEYCOMB = ((1, 1), (-1, 2))
FCC = ((2, 2, 0), (2, 0, 2), (0, 2, 2))

TRIANGULAR = {100: (FLAT, (10, 10)), 108: (TILTED, (6, 18)), 144: (FLAT, (12, 12))}
PYROCHLORE = {48: (FCC, (2, 2, 3)), 64: (FCC, (2, 2, 4)), 96: (FCC, (2, 2, 6)), 108: (FCC, (3, 3, 3))}

CASES = {
    "honeycomb_0": dict(
        cell="honeycomb((7, 7))", options=dict(pairs=14, triples=8, fours=14, chiral=6, local=14, odd=8, bonds=(0,), far=32),
        couplings=(1, 0), search=None, fine=None, cells={98: ((HONEYCOMB, (7, 7)), None, -0.545967)})}
for n, best in ((48, -0.5028), (64, -0.4965274), (96, -0.49572), (108, -0.48923)):
    CASES[f"pyrochlore_{n}"] = dict(
        cell=f"pyrochlore({PYROCHLORE[n][1]})", options=dict(pairs=99, triples=8, hang=3, fours=2, chiral=6, local=99, odd=6),
        couplings=(1,), search=None, fine=None, cells={n: (PYROCHLORE[n], -0.5303575, best)},
        plan=((3e-2, 250), (1e-2, 400), (3e-3, 500)), polish=60)
for n, best in ((100, -0.510721), (108, -0.51268), (144, -0.51218)):
    vectors, shape = TRIANGULAR[n]
    CASES[f"triangular_{n}_0.125"] = dict(
        cell=f"triangular({shape}, {vectors})", options=dict(pairs=999, triples=8, fours=8, chiral=6, local=999, odd=8, bonds=(0,)),
        couplings=(1, "1/8"), search=None, fine=None, cells={n: (TRIANGULAR[n], -0.53498, best)}, plan=((1e-3, 450),), polish=40)
