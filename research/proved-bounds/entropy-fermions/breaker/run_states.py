"""The cases for states.py.  usage: python3 run_states.py small|mid|real"""
import sys
import numpy as np
import refeval as r, states as s
which = sys.argv[1]
def prob(name, L=None):
    p = r.Problem(r.read(name), log=lambda *a, **k: None)
    if L is None: _, L = r.iterate(p, {q: np.zeros((len(v),) * 2) for q, v in p.plA.items()}, 30, log=lambda *a, **k: None)
    else: L = r.load_L(f"/tmp/ef_ref/L/{L}_L.npz")
    return p, L
both = lambda *f: (lambda sp, H: sum([g(sp, H) for g in f], []))
if which == "small":
    p, L = prob("small/tj5")
    for sg in ((1, 1), (1, -1), (-1, -1)):
        for u, d in ((4, 4), (5, 4), (4, 3), (3, 1), (7, 1)):
            s.run("small/tj5", s.Cell((3, 1), (-1, 3), *sg), u, d, both(s.ground(), s.random_states(2)), L, p, label=f"10 sites, signs {sg}")
    p, L = prob("small/U8_5")
    for T, sg, u, d in ((((3, 0), (0, 3)), (1, -1), 4, 3), (((3, 0), (0, 3)), (1, 1), 4, 4), (((3, 1), (-1, 3)), (-1, 1), 3, 3), (((3, 1), (-1, 3)), (1, 1), 8, 2), (((3, 0), (0, 3)), (-1, 1), 7, 3)):
        s.run("small/U8_5", s.Cell(*T, *sg), u, d, both(s.ground(), s.random_states(2)), L, p, label=f"{T}, signs {sg}")
if which == "wrong":                                                     # the test must notice a wrong map and a wrong sign
    import refeval
    rng = np.random.default_rng(3)
    s.run("small/tj5", s.Cell((3, 1), (-1, 3), 1, -1), 4, 3, s.random_states(1), scramble=lambda Q: [Q[1], Q[0]] + Q[2:], single=False, label="two sites of Q exchanged")
    old = refeval.order_sign; refeval.order_sign = lambda D, order: np.ones(len(D))
    s.run("small/tj5", s.Cell((3, 1), (-1, 3), 1, -1), 4, 3, s.random_states(1), single=False, label="signs of the reordering left out"); refeval.order_sign = old
if which == "mid":
    p, L = prob("tj04_box8", "tj04_box8"); C18 = ((3, 3), (-3, 3))
    for sg, u, d in (((1, 1), 2, 2), ((1, -1), 14, 2), ((1, 1), 15, 1), ((-1, 1), 16, 1)):
        s.run("tj04_box8", s.Cell(*C18, *sg), u, d, both(s.ground(4), s.random_states(1)), L, p, label=f"18 sites, signs {sg}", single=False)
    p, L = prob("U15_7", "U15_7")
    for sg, u, d in (((1, 1), 17, 2), ((1, -1), 2, 1), ((-1, 1), 17, 16)):
        s.run("U15_7", s.Cell(*C18, *sg), u, d, both(s.ground(4), s.random_states(1)), L, p, label=f"18 sites, signs {sg}", single=False)
if which == "25":                                                        # smallest torus on which the ten-site cluster fits
    p, L = prob("tj04", "tj04")
    s.run("tj04", s.Cell((3, 4), (-4, 3)), 22, 1, both(s.ground(4), s.random_states(1)), L, p, label="25 sites", single=False)
if which == "real":                                                      # cells of the benchmark, nearly polarised or dilute electrons (many signs, few configurations)
    one = s.random_states(1); g1 = lambda sp, H: s.ground(3)(sp, H)[1:2]
    for sg, u, d in (((1, 1), 62, 1), ((1, -1), 62, 1), ((1, -1), 1, 1)):
        s.run("tj04", s.Cell((8, 0), (0, 8), *sg), u, d, both(g1, one), label=f"8 x 8 {'PA' if sg[1] < 0 else 'P'}", single=False, spin=False)
    for u, d in ((47, 1), (1, 1), (48, 46)): s.run("U8_tm02", s.Cell((6, 0), (0, 8), 1, -1), u, d, both(g1, one), label="6 x 8 PA", single=False, spin=False)
    s.run("U12_tm03", s.Cell((8, 0), (0, 10)), 79, 1, both(g1, one), label="8 x 10 P", single=False, spin=False)
