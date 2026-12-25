"""Does check.py notice wrong certificates?  Its geometry() is called on copies of the stored headers with one thing changed.
usage: python3 mutate.py"""
import copy, sys, random
sys.path.insert(0, "/tmp/entropy_breaker_copy")
import check, lattices
random.seed(1)
def verdict(c):
    import io, contextlib
    try:
        with contextlib.redirect_stdout(io.StringIO()): r = check.geometry(c)
        return "accepted, cells " + str(sorted(n for n, _ in r[2]))
    except (AssertionError, IndexError, KeyError, TypeError) as e: return "refused: " + (str(e)[:70] or type(e).__name__)
for name in ("kagome16", "shuriken14", "honeycomb14b", "honeycomb14_J2", "shastry8_15", "pyrochlore13"):
    c = check.load(f"/tmp/entropy_breaker_copy/certificates/{name}.npz"); print(name, "| unchanged:", verdict(c))
    refused = tried = 0
    for j, (a, b, R, Q) in enumerate(c["overlaps"]):          # two sites of Q exchanged; right only if that is again a symmetry of the lattice
        for x in range(len(Q)):
            for y in range(x):
                d = dict(c); q = list(Q); q[x], q[y] = q[y], q[x]; d["overlaps"] = [o if k != j else (a, b, R, q) for k, o in enumerate(c["overlaps"])]
                tried += 1; refused += verdict(d).startswith("refused")
    print("   two sites of an overlap exchanged: refused", refused, "of", tried)
    d = dict(c); w = copy.deepcopy(c["weights"]); w[0][0][2] = str(lattices.Fr(w[0][0][2]) + lattices.Fr(1, 2 ** 40)); d["weights"] = w; print("   one weight + 2^-40:", verdict(d))
    d = dict(c); w = copy.deepcopy(c["weights"]); w[0][0][0] = list(c["clusters"][0][0][0]); w[0][0][1] = list(c["clusters"][0][0][-1]); d["weights"] = w; print("   a weight moved to a far pair:", verdict(d))
    P, cc = c["clusters"][0]
    d = dict(c); far = [p for p in P if p not in cc][0]; d["clusters"] = [([p for p in P if p != far] + [far], [far])]; print("   another site as c:", verdict(d))
    small = {"kagome16": [[4, 0], [0, 4]], "shuriken14": [[3, 0], [0, 3]], "honeycomb14b": [[4, 0], [0, 4]], "honeycomb14_J2": [[3, 0], [0, 3]], "shastry8_15": [[3, 0], [0, 3]], "pyrochlore13": [[-1, 1, 1], [1, -1, 1], [1, 1, -1]]}[name]
    d = dict(c); d["cells"] = [small]; print("   a small cell", small, ":", verdict(d))
