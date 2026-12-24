"""raw features of the two-body response along chains of psi0: rfeats.py state out chunks seed [tau] [diag] [samples per chain and chunk]. Resumable; chains keep their place in out_chain.npz"""
import sys, os, time, numpy as np, cbf, rbf, hubbf as H
st, d = cbf.load(sys.argv[1]); out, n, seed = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); tau = float(sys.argv[5]) if len(sys.argv) > 5 else .4; diag = int(sys.argv[6]) if len(sys.argv) > 6 else 0; per = int(sys.argv[7]) if len(sys.argv) > 7 else 4; nc = 128; L = st.geo.L; R = rbf.Resp(st, tau, bool(diag)); lab = np.arange(R.P, dtype=np.int32); ck = out + "_chain.npz"; done = 0
if os.path.exists(ck): z = np.load(ck); x, r, done = z["x"], z["rng"], int(z["done"])
else: r = H.seeds(nc, seed); x = (d["x"] if "x" in d else H.random_conf(st.geo.lat, nc, st.N // 2, st.N // 2, seed))[np.arange(nc) % (len(d["x"]) if "x" in d else nc)].copy(); st.run(x, r, burn=40 if "x" in d else 300, ns=0, eloc=False)
while done < n:
    t = time.time(); c = st.run(x, r, ns=per, thin=4, eloc=False)[0].reshape(-1, L); t1 = time.time(); f, h, e, l, bad = R.feat(c, lab, R.P); np.savez(f"{out}_{done}.tmp.npz", f=f, fh=h, e=e, x=c); os.replace(f"{out}_{done}.tmp.npz", f"{out}_{done}.npz"); done += 1; np.savez(ck, x=x, rng=r, done=done); print(done, round(t1 - t, 1), round(time.time() - t1, 1), e.mean() / L, bad, flush=True)
