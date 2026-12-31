"""Where does the U dependence sit? swap.py U base.npz other.npz chains samples burn spec...: energy at U of the base state with some blocks taken from the other one.
A spec is a comma list of blocks (Phi b f0 fm hop kap ja J), "none", "all", or "w=0.5" for the state part of the way (rule.mix); "block*1.5" scales a block of the base instead."""
import sys, time, numpy as np, cbf, hubbf as H, rule
U = float(sys.argv[1]); (A, d), (B, _) = cbf.load(sys.argv[2]), cbf.load(sys.argv[3]); nc, ns, burn = map(int, sys.argv[4:7]); L = A.geo.L; Q = [q for q in cbf.KEYS if q != "prof"]
for spec in sys.argv[7:]:
    if spec[:2] == "w=": st = rule.mix(A, B, float(spec[2:]), U=U)
    else:
        k = {q: getattr(A, q).copy() for q in cbf.KEYS}
        for s in {"none": [], "all": Q}.get(spec, spec.split(",")):
            n, _, f = s.partition("*")
            for q in ("w", "u", "v") if n == "J" else (n,): k[q] = k[q] * float(f) if f else getattr(B, q)
        P, b = k.pop("Phi"), k.pop("b"); st = cbf.State(A.geo, A.N, P, b, U=U, t2=A.t2, **k)
    x = H.random_conf(A.geo.lat, nc, A.N // 2, A.N // 2, 5); r = H.seeds(nc, 5); st.run(x, r, burn=burn, eloc=False); oc, oe, _, _ = st.run(x, r, ns=ns); e = oe.mean(0) / L
    print(f"U {U:g} {spec:28s} E {e.mean():.5f} +- {e.std(ddof=1) / np.sqrt(nc):.5f} D {(oc == 3).sum(2).mean() / L:.4f} var/L {oe.var() / L:.3f}", flush=True)
