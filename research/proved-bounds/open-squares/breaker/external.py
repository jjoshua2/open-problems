"""The floor of the infinite plain square lattice (-0.6757537, external certificate #277352) proved again with my own expansion.

    python3 external.py /tmp/brk_b/ext277352/run.py.txt

Only the numbers are taken from the external file: it is read as text, never run. SHA-256 is compared with the pinned one.
The witness: integer matrices z, one per symmetry sector of a list of operators with up to three spins on a 22 x 22 patch. For each
sector, sum_cd (z'z)_cd <Q_c' Q_d> >= 0 with Q_c = sum over the group of character * image of O_c. No rounding is involved here,
because z'z of an integer matrix is formed exactly. Adding multiples of <[H, i X Y Z]> = 0 the sum must become
    const + nn * <Z_0 Z_1> + rest,   |rest| <= sum of |coefficients|,
so <Z_0 Z_1> >= -(const + rest)/nn and E/N = 2 bonds * 3/4 * <Z_0 Z_1>. The patch has open margins, so the identity holds on the
infinite lattice and on every torus with 24 or more sites across.
"""
import ast, base64, ctypes, hashlib, itertools, json, lzma, os, sys, time
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
from fractions import Fraction as F
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
C = ctypes.CDLL(os.path.join(HERE, "build", "plane.so"))
C.plane_result.restype = ctypes.c_long
ptr = lambda a: a.ctypes.data_as(ctypes.c_void_p)
MINE = {0: 0, 1: 3, 2: 1, 3: 4, 4: 6, 5: 5, 6: 2}          # their operator numbers -> those of states.cpp

raw = open(sys.argv[1], "rb").read()
assert hashlib.sha256(raw).hexdigest() == "d1acd27e5cbeb1502f43b552e9cb31962fca98512b2f7eca137abe3b2169f38b"
text = raw.decode()
i = text.index("\nSOS = ") + 7
payload = lzma.decompress(base64.b85decode(ast.literal_eval(text[i:text.index("\n)", i) + 2])))
header, body = payload.split(b"\n", 1)
w, params, ranks, triples, multipliers, scales = json.loads(header)
rad, pr, tr, rc, extended = params
b = np.frombuffer(body, np.uint8).reshape(3, -1).astype(np.int64)
data = b[0] + (b[1] << 8) + (b[2] << 16)
data -= (data >> 23) << 24                                # 24-bit two's complement
print("patch", w, "params", params, "ranks", ranks, "stationary triples", len(triples), "numbers", len(data))

# ---- operator lists: the order in which the external file stores its columns (its rule, written again)
xy = lambda s: (s // w, s % w)
r2 = lambda s: sum((2 * c - w + 1)**2 for c in xy(s))      # squared distance from the centre, times 4
d2 = lambda s, t: sum((p - q)**2 for p, q in zip(xy(s), xy(t)))
inside = [s for s in range(w * w) if r2(s) <= rad]
one, zero, two = [(0, s) for s in inside], [(1,)], []
for s, t in itertools.combinations(inside, 2):
    r, d = max(r2(s), r2(t)), d2(s, t)
    if d > pr: continue
    if d <= 5 and r <= 40: two.append((4, s, t))
    if d <= (1 if r > 85 else 2 if r > 64 else 10 if r > 52 else pr) and r <= 226:
        one.append((2, s, t))
        if r <= 116: zero.append((3, s, t))
for a in itertools.combinations([s for s in inside if r2(s) <= rc], 3):
    r, ds = max(map(r2, a)), [d2(*e) for e in itertools.combinations(a, 2)]
    if max(ds) > tr or sum(ds) > (12 if r <= 16 else 10 if r <= 20 else 8 if r <= 32 else 6): continue
    zero.append((5, *a))
    one += [(6, s, *[t for t in a if t != s]) for s in a]
print("operators of spin 1, 0, 2:", len(one), len(zero), len(two))


def move(h, s):
    x, y = xy(s)
    if h & 1: x = w - 1 - x
    if h & 2: y = w - 1 - y
    return y * w + x if h & 4 else x * w + y


def image(h, op):
    """h applied to an operator: standard order of the sites and the sign this costs."""
    k, a = op[0], [move(h, s) for s in op[1:]]
    if k == 6: return (6, a[0], *sorted(a[1:])), 1
    sign = (-1)**sum(a[i] > a[j] for i in range(len(a)) for j in range(i + 1, len(a))) if k in (2, 5) else 1
    return (k, *sorted(a)), sign


C.plane_reset()
t0, pos, at, squares = time.time(), 0, 0, 0
for ops in (one, zero, two):
    index = {o: i for i, o in enumerate(ops)}
    assert len(index) == len(ops)
    n = len(ops)
    where, sign = np.empty((8, n), int), np.empty((8, n), int)
    for h in range(8):
        for i, o in enumerate(ops):
            p, s = image(h, o)
            where[h, i], sign[h, i] = index[p], s           # KeyError here if the list were not closed under the group
    ty = np.array([MINE[o[0]] for o in ops], np.int32)
    ln = np.array([len(o) - 1 for o in ops], np.int32)
    co = np.zeros((n, 6), np.int32)
    for i, o in enumerate(ops):
        for k, s in enumerate(o[1:]): co[i, 2 * k:2 * k + 2] = xy(s)
    for label in (0, 4, 3, 7, 1):
        group = range(4 if label == 1 else 8)
        chi = np.array([(-1)**bin(label & h).count("1") for h in group])
        # chi must be a character of that group (composition of the moves)
        for g, h in itertools.product(group, repeat=2):
            gh = [k for k in group if all(move(k, s) == move(g, move(h, s)) for s in (0, 1, w + 2))]
            assert len(gh) == 1 and chi[gh[0]] == chi[g] * chi[h]
        f = chi[:, None] * sign[list(group)]
        W = where[list(group)]
        ids = np.nonzero((W[0] == W.min(axis=0)) & (((W == W[0]) * f).sum(axis=0) > 0))[0]
        rank = ranks[at]
        z = data[pos:pos + len(ids) * rank].reshape(rank, len(ids)).copy()
        for row, scale in zip(z, scales[at], strict=True): row[:] = (row * scale + (1 << 19)) >> 20
        pos += len(ids) * rank; at += 1
        if not rank: continue
        assert max(sum(int(v)**2 for v in col) for col in z.T) < 1 << 62       # so every entry of z'z fits in 64 bits (Cauchy-Schwarz)
        gram = z.T @ z                                       # exact
        squares += rank
        for h in group:
            i, j = np.nonzero(gram)
            c = (gram[i, j] * f[h, ids[j]]).astype(np.int64)
            left, right = ids[i], W[h, ids[j]]
            C.plane_add(ctypes.c_long(len(i)), *(ptr(np.ascontiguousarray(a)) for a in (ty[left], ln[left], co[left], ty[right], ln[right], co[right], c)))
    print("list of", n, "done", round(time.time() - t0), "s", flush=True)
assert pos == len(data) and at == len(ranks)
for a, c in zip(triples, multipliers):
    assert len({tuple(p) for p in a}) == 3
    C.plane_stationary(ptr(np.array(a, np.int32).ravel().copy()), ctypes.c_int64(int(c) << 22))   # the file counts in units of 2^22
hi, lo = np.empty(3, np.int64), np.empty(3, np.uint64)
count = C.plane_result(ptr(hi), ptr(lo))
const, nn, rest = ((int(a) << 64) + int(b) for a, b in zip(hi, lo))
assert nn > 0
floor = -F(3 * (const + rest), 2 * nn)
print("squares", squares, "moments", count, "const, nn, rest in units of the file:", const / 2**22, nn / 2**22, rest / 2**22)
print("floor of the infinite plain square lattice, S.S per site:", float(floor))
used = F(-11887985106523, 17592186598610)
print("used in table.py:", float(used), "->", "confirmed" if floor >= used else "NOT confirmed")
