"""My periodic cells (cells.py) against the official builder: the functions square_bonds, shastry_dimers, frustrated_cluster (with their tables) are
cut out of the verifier's hamiltonians.py (pure numpy, read before use), and every bond list is compared site by site through the coordinates.
The verifier has no builder for kagome-2r3x2r3-4x4; that cell is compared with the leaderboard's cluster note: 4 x 4 copies of the supercell with edge
vectors of length 2 sqrt 3 (in units of |a1|), turned by 30 degrees from a1, a2, 60 degrees apart, 576 sites.
usage: python3 official.py"""
import ast, itertools, math
import numpy as np
import cells
SRC = "/tmp/up/verifier/qrec_verify/hamiltonians.py"
tree = ast.parse(open(SRC).read()); text = open(SRC).read(); space = {}
names = {"site", "square_bonds", "shastry_dimers", "frustrated_cluster", "_PYRO", "FRUSTRATED", "SHURIKEN_SQUARE", "NNN_DISTANCE"}
for node in tree.body:
    nm = getattr(node, "name", None) or (node.targets[0].id if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name) else None)
    if nm in names: exec(compile(ast.Module([node], []), "verifier", "exec"), space)
for name, cert, kind, ext, J in cells.CASES:
    S, seen, bonds, canon, G, d, conv = cells.benchmark(kind, ext)
    mine = {}
    for (a, b), k in bonds.items(): mine.setdefault(k, set()).add((a, b))
    if ext == [[8, 8], [16, -8]]:
        a1, a2 = np.array([1, 0.]), np.array([.5, math.sqrt(3) / 2])
        e = [np.array(r) / 4 @ np.array([a1, a2]) for r in ext]; ang = lambda u, v: math.degrees(math.acos(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))
        print(f"{name}: supercell edges of length {np.linalg.norm(e[0]):.6f}, {np.linalg.norm(e[1]):.6f} (2 sqrt 3 = {2 * math.sqrt(3):.6f}), {ang(*e):.4f} degrees apart, turned from a1 by {ang(e[0], a1):.4f} and {ang(e[1], a1):.4f}, {len(S)} sites")
        continue
    if kind == "shastry":
        L = 2 * ext[0][0]; nn, _ = space["square_bonds"](L, L, ("P", "P")); dim = space["shastry_dimers"](L, "P")
        at = np.array([seen[tuple(canon([(i // L, i % L)])[0].tolist())] for i in range(L * L)]); lists = {"J": nn, "Jd": dim}
    else:
        cl = space["frustrated_cluster"](kind, [ext[k][k] for k in range(d)])
        A = {"kagome": np.array([[1, 0.], [.5, 3 ** .5 / 2]]), "honeycomb": np.array([[1, 0.], [.5, 3 ** .5 / 2]]), "shuriken": np.eye(2), "pyrochlore-cubic": np.eye(3)}[kind]
        f = {"kagome": 2, "honeycomb": 3, "shuriken": 4, "pyrochlore-cubic": 8}[kind]
        x = np.array(cl["coords"]) @ np.linalg.inv(A) * f; q = np.rint(x).astype(int); assert np.abs(x - q).max() < 1e-6
        at = np.array([seen[tuple(p)] for p in canon(q).tolist()]); lists = {"J": cl["nn"]}
        if kind == "honeycomb": lists["J2"] = cl["nnn"]
    assert len(set(at.tolist())) == len(S)
    ok = all({(min(at[i], at[j]), max(at[i], at[j])) for i, j, s in v if s == 1} == mine[k] and len(v) == len(mine[k]) for k, v in lists.items())
    print(f"{name}: {len(S)} sites, bonds {({k: len(v) for k, v in lists.items()})}, identical to mine: {ok}", flush=True)
