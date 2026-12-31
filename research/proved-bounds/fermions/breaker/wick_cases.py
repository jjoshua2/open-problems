import sys
sys.path.insert(0, "/tmp/brk_c")
from wick_run import *
NB5 = ["U8_n0875","U8_tm02_n0875","U8_n1","U12_n0875","U12_tm05_n0875","U12_tp025_n0875","U4_n0875","U4_n1","U6_n1","U2_n1"]
NB4 = ["box4_U8_n0875","box4_U8_n1"]
which = sys.argv[1]
rng = np.random.default_rng(20261224)
def rand_orb(V, n): return np.linalg.qr(rng.normal(size=(V, n)))[0]
def waves(Lx, Ly, anti, n):
    """n real plane-wave orbitals: full +k/-k pairs in random order (translation invariant determinant); n may be off by one."""
    x, y = np.meshgrid(np.arange(Lx), np.arange(Ly), indexing="ij"); x, y = x.ravel(), y.ravel()
    ks = [(2*np.pi*a/Lx, 2*np.pi*(b + (0.5 if anti else 0))/Ly) for a in range(Lx) for b in range(Ly)]
    used, cols = set(), []
    for i in rng.permutation(len(ks)):
        k = ks[i]; key = tuple(np.round(np.cos([k[0], k[1], k[0]+k[1]]), 9))
        if key in used: continue
        used.add(key)
        c, s = np.cos(k[0]*x + k[1]*y), np.sin(k[0]*x + k[1]*y)
        new = [v / np.linalg.norm(v) for v in (c, s) if np.linalg.norm(v) > 1e-6]
        if len(cols) + len(new) <= n: cols += new
        if len(cols) == n: break
    return np.array(cols).T
if which == "a":
    c5 = [symmetrise_beta(c) for c in load(NB5)]; c4 = [symmetrise_beta(c) for c in load(NB4)]
    print("largest change of beta by averaging over the point operations:", {c["name"]: f"{c['beta_asym']:.1e}" for c in c5 + c4}, flush=True)
    test("closed set of plane waves, 14+14", 6, 6, False, spin_states(*[waves(6, 6, False, 14)]*2), False, c5)
    test("closed set of plane waves, 29+29", 8, 8, True, spin_states(*[waves(8, 8, True, 29)]*2), False, c5)
    test("polarised plane waves, averaged over spin rotations", 5, 7, True, spin_states(waves(5, 7, True, 14), waves(5, 7, True, 6)), False, c5)
    test("closed set of plane waves", 4, 6, False, spin_states(*[waves(4, 6, False, 9)]*2), False, c4)
if which == "b":
    c5 = [symmetrise_beta(c) for c in load(NB5)]
    p = rand_orb(35, 13)
    test("random orbitals 13+13, averaged over 35 translations", 5, 7, True, spin_states(p, p), True, c5)
if which == "c":
    c4 = [symmetrise_beta(c) for c in load(NB4)]
    test("random orbitals 9+4, averaged over 16 translations and spin rotations", 4, 4, True, spin_states(rand_orb(16, 9), rand_orb(16, 4)), True, c4)
if which == "d":
    c5 = [symmetrise_beta(c) for c in load(NB5)]
    p = rand_orb(36, 16)
    test("random orbitals 16+16, averaged over 36 translations", 6, 6, False, spin_states(p, p), True, c5)
if which == "break":                    # sensitivity: one entry of Z changed by one part in 1e6
    c = symmetrise_beta(load(["U8_n0875"])[0])
    b = c["blocks"][0]; i, j, k = np.argwhere(abs(b["full"]) > 0.05)[7]
    print("changing Z", i, j, b["shifts"][k], b["full"][i, j, k], "by one part in a million"); b["full"][i, j, k] *= 1 + 1e-6
    test("closed set of plane waves, 14+14", 6, 6, False, spin_states(*[waves(6, 6, False, 14)]*2), False, [c])
if which == "e":                        # sectors of the particle-hole image: V electrons, strongly polarised
    c5 = [symmetrise_beta(c) for c in load(NB5)]
    test("polarised plane waves 25+11, averaged over spin rotations", 6, 6, False, spin_states(waves(6, 6, False, 25), waves(6, 6, False, 11)), False, c5)
    test("polarised plane waves 39+25, averaged over spin rotations", 8, 8, False, spin_states(waves(8, 8, False, 39), waves(8, 8, False, 25)), False, [c for c in c5 if c["name"] in ("U4_n1", "U8_n1")])
