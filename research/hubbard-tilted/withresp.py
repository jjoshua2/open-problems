"""Put the response coefficients of another cell with the same stripe period on a state: withresp.py state.npz response.npz out.npz [factor]"""
import sys, numpy as np, cbf, ppf, prf
f = sys.argv[1]; b, d = cbf.load(f); s = ppf.State(b, d["F"] if "F" in d else ppf.slater(np.linalg.qr(b.Phi)[0])); r = np.load(sys.argv[2]); k = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0; c0 = float(r["c0"]); R = prf.Resp(s); assert len(r["coef"]) == R.P; s.save(sys.argv[3], x=d["x"], coef=k * r["coef"] / c0, c0=1.0, it=0); print("c0 of the source", c0)
