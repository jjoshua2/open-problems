"""The rule with inputs carried towards the basis-set limit. H2: aug-cc-pVTZ and QZ plus a fixed share of their difference (singlet 0.476,
which reproduces the exact H2 energy -1.1381329 at 2.0 bohr, Pachucki 2010 / Kolos-Wolniewicz; triplet 243/781, X^-5). H4 miss: cc-pVTZ, and DZ-TZ by X^-3."""
import json, re, numpy as np
from heis import heis
v = {N: heis(N)[0] for N in (8, 10, 12, 14)}; Ns = np.array(sorted(v)); A = np.stack([np.ones(4), 1/Ns, 1/Ns**2], 1); einf = .25-np.log(2)
c = np.linalg.lstsq(A, np.array([v[n] for n in Ns])-einf*Ns, rcond=None)[0]; eh = lambda N: v[N] if N in v else einf*N+c@[1, 1/N, 1/N**2]
h = {}
for l in open("results/h2_basis.txt"):
    q = l.split(); 
    if len(q) > 6: h[q[0], float(q[1])] = float(q[3]), float(q[5])
dz = {1.6: .0032928, 2.0: -.0009752, 2.4: -.0018746, 2.8: -.0018445, 3.2: -.0015529, 3.6: -.0012326}
tz = {float(l.split()[2]): float(re.search(r"triple (\S+)", l)[1]) for l in open("results/h4_tz.txt")}
print("rule minus LR-DMC, mHa per atom, for 10/30/50 atoms: old inputs | H2 at the limit, m in TZ | both extrapolated; J limit, m TZ, m limit (mHa)")
for R in dz:
    t, q = np.array(h["aug-cc-pvtz", R]), np.array(h["aug-cc-pvqz", R]); lim = q+(q-t)*np.array([.476, 243/781]); ml = tz[R]+(tz[R]-dz[R])*8/19; o = []
    for (S, T), m in ((t, dz[R]), (lim, tz[R]), (lim, ml)):
        J = T-S; V = (S+3*T)/4+1; d = []
        for N in (10, 30, 50):
            I = json.load(open(f"/home/user/qv/instances/Hchain/chain_{N}_O_R{R:g}_none.json")); ld = [r["energy"]/N for r in I["rows"] if r["method"] == "LR-DMC"][0]
            d.append(((-N/2+(N-1)*V+J*eh(N)+(N-2)*m)/N-ld)*1e3)
        o.append("/".join(f"{x:+.2f}" for x in d))
    print(R, " | ".join(o), " J %.5f m %.2f %.2f  singlet limit %.7f"%(lim[1]-lim[0], tz[R]*1e3, ml*1e3, lim[0]))
