import json, numpy as np
from heis import heis, h2
v = {N: heis(N)[0] for N in (8, 10, 12, 14)}; Ns = np.array(sorted(v)); A = np.stack([np.ones(4), 1/Ns, 1/Ns**2], 1); einf = .25-np.log(2)
c = np.linalg.lstsq(A, np.array([v[n] for n in Ns])-einf*Ns, rcond=None)[0]; eh = lambda N: v[N] if N in v else einf*N+c@[1, 1/N, 1/N**2]
m4 = {1.0: .0437306, 1.2: .0205804, 1.4: .0090842, 1.6: .0032928, 1.8: .0004220, 2.0: -.0009752, 2.4: -.0018746, 2.8: -.0018445, 3.2: -.0015529, 3.6: -.0012326}
for R in m4:
    S, T = h2(R); J = T-S; V = (S+3*T)/4+1; o = [f"R {R} J {J:.5f}"]
    for N in (10, 30, 50):
        e = (-N/2+(N-1)*V+J*eh(N)+(N-2)*m4[R])/N; I = json.load(open(f"/home/user/qv/instances/Hchain/chain_{N}_O_R{R:g}_none.json"))
        ld = [r["energy"]/N for r in I["rows"] if r["method"] == "LR-DMC"][0]; lv = min(r["energy"]/N for r in I["rows"] if r["bound_type"] == "variational")
        o.append(f"N={N}: rule {e:.6f} LR-DMC {ld:.6f} diff {(e-ld)*1e3:+.2f}, listed variational {(lv-ld)*1e3:+.2f}")
    print("  ".join(o), flush=True)
