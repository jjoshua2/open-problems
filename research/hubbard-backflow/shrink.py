"""Drop the outer field shells of a state: shrink.py in out rh"""
import sys, numpy as np, pbf
s, d = pbf.load(sys.argv[1]); g = pbf.Geo(s.geo.lx, s.geo.ly, s.geo.lam, int(sys.argv[3]), s.geo.rb, s.geo.mix); K = g.K; k = {q: getattr(s, q) for q in s.KEYS}
assert (g.nb == s.geo.nb[:, :K]).all(); k["h"] = k["h"][:, :, :K].copy(); k["e"] = k["e"][:, :, :K].copy(); k["t"] = k["t"][:, :K].copy(); pbf.PState(g, *s.N, s.Phi, s.U, **k).save(sys.argv[2], **({"x": d["x"]} if "x" in d else {}))
