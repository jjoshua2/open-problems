"""Verifier package of a paired state with response: make.py state.npz outdir LX LY. Written in the site order x * LY + y of the listed cell LX x LY; a state trained on LY x LX is transposed, on a square cell with the extra word turn.
Also writes configs.npz, 48 configurations with log psi from scratch, signs for electrons ordered by site."""
import os, shutil, sys, numpy as np, ppf, prf, hubbf as H
s, d = ppf.load(sys.argv[1]); out, X, Y = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); turn = "turn" in sys.argv; os.makedirs(out, exist_ok=True); g = s.geo; L = g.L; b = s.b; R = prf.Resp(s); l = g.lat
if (g.lx, g.ly) in H.SKEW: import test_tilt; p, red = test_tilt.tilted(g.ly // 2, g.ly // 2); at = {v: i for i, v in enumerate(p)}; q = np.array([at[red(int(u), int(v))] for u, v in zip(l.x, l.y)])      # tilted square: points of the half-open square by x, then y
elif (g.lx, g.ly) == (X, Y) and not turn: q = np.arange(L)
else: assert (g.ly, g.lx) == (X, Y); q = l.y * Y + l.x                       # q[own site] = listed site
o = np.argsort(q); q2 = np.concatenate([q, L + q]); o2 = np.argsort(q2); site = lambda a: q[a][o].astype(np.int32); M = lambda a: a[np.ix_(o, o)]
z = dict(L=L, N=s.N, U=s.U, t2=b.t2, lattice=[X, Y], stripes_apart=g.lam, nn=site(g.nn), nbB=site(g.nbB), dg=site(b.dg), F=s.F[np.ix_(o2, o2)], prof=b.prof[o], w=M(b.w), u=M(b.u), v=M(b.v), nsh=R.nsh, ncl=R.ncl, nbS=site(R.nbS), shS=R.shS, ycl=R.ycl[o], eta=R.eta[o], g=M(R.g), b_=M(R.b), coef=d["coef"], c0=d["c0"], **{k: getattr(b, k) for k in ("b", "f0", "fm", "hop", "kap", "ja")}, **({k: getattr(g, k)[o] for k in ("sB", "sn", "sd")} if hasattr(g, "wrap") else {}))
np.savez_compressed(os.path.join(out, "state.npz"), **z); h = os.path.dirname(os.path.abspath(__file__)); [shutil.copy(os.path.join(h, f), out) for f in ("host_state.py", "host.cpp", "prf.cpp", "cbf.cpp")]
x = d["x"][:48].astype(np.int8); f, _, _, lp, sg = R.feat(x, h=False); a = float(d["c0"]) + f @ d["coef"]
def order(c): r = np.concatenate([q[np.flatnonzero(c & 1)], L + q[np.flatnonzero(c >> 1)]]); return (-1) ** (sum((r[i + 1:] < r[i]).sum() for i in range(len(r))))      # from the order of the own sites to the order of the listed ones
sign = sg * np.sign(a) * np.array([order(c) for c in x]); y = np.empty_like(x); y[:, q] = x; np.savez(os.path.join(out, "configs.npz"), x=np.concatenate([y >> 1, y & 1], 1).astype(np.int8), logpsi=lp + np.log(abs(a)) + 1j * np.where(sign < 0, np.pi, 0.0))
