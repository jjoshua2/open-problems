"""Known 6x48 states (VarBench record and PR #30's checkpoint): energies per site against -0.67269(3) and -0.67303(4)."""
import sys, time, numpy as np, hubbf as H
f, ns, single, burn = sys.argv[1], int(sys.argv[2]), sys.argv[3] == "single", int(sys.argv[4])
lat, Z, c, w, u = H.load_6x48(f); st = H.State(lat, H.tensor(lat, Z, c), w, u); nc = 64
x = H.random_conf(lat, nc, 132, 132, 11); r = H.seeds(nc, 12); t = time.time(); _, _, l, info = st.run(x, r, seeded=False, burn=burn, ns=1, single=True, eloc=False); print("burn", time.time() - t, info, "lpsi", l.mean(), l.std())
t = time.time(); oc, oe, ol, info = st.run(x, r, ns=ns, thin=1, single=single); dt = time.time() - t; m, s1, s2 = H.blockerr(oe / 288)
print(f"E/site {m:.6f} +- {s1:.6f} (indep {s2:.6f}) var {oe.var():.2f}; {dt:.0f}s, {oe.size / dt:.0f} samples/s, acc {info[0]:.3f}, drift {info[1]:.1e}, bad {info[2]}; halves {oe[:ns//2].mean()/288:.6f} {oe[ns//2:].mean()/288:.6f}")
