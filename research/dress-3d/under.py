"""Refit the front of a dressed state with the factor frozen; parameters that move the zeros stay shared with the factor.
python under.py parent.npz out.npz electrons rs iterations tau "terms" draws      (numbers of the factor from parent_forecast.json)"""
import json, sys, numpy as np, fn3, opt3, vmc3
a, out, N, rs, its, tau, terms, draws = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), sys.argv[7].split(), int(sys.argv[8])
g = fn3.Gas(N, rs); z = np.load(a); ref = {k: z[k] for k in fn3.KEYS}; q = json.load(open(a[:-4] + "_forecast.json")); D, T = np.array(q["D"]), q["T"]; put = lambda P, x, h: np.savez(out, x=x, hist=h, D=D, T=T, **P, **{"ref_" + k: v for k, v in ref.items()})
P, x, h = opt3.run(g, ref, terms, its, z["x"], tau, abs(hash(out)) % 10**6, draws=draws, thin=8, T=T, D=D, ref=ref, avg=.6 if its > 2 else 0., save=put); put(P, x, h)
