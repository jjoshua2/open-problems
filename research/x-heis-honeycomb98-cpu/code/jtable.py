"""Host samples of pair x Jastrow, with neighbor data, then the 3x3 solve for the two-step polynomial.
python jtable.py host.npz jast.npz out.npz samples_per_chain seed [chains]"""
import sys, time, numpy as np, scipy.linalg as sl, pj, pjrun, pj2, pj3
host, jast, out, n, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
C = int(sys.argv[6]) if len(sys.argv) > 6 else 32
f = np.ascontiguousarray(np.load(host)["f"])
v = np.load(jast)["vj"] if jast != "none" else np.zeros(int(pjrun.CLS.max()+1))
cls = pjrun.CLS; BI, BJ = pjrun.BI, pjrun.BJ
rng = np.random.default_rng(seed); np.random.seed(seed)
X = np.array([rng.permutation(np.repeat([1, -1], 49)) for _ in range(C)], np.int8)
t0 = time.time()
lp = [pj.slogdet(f, X[c])[1] + pj.jast(X[c], cls, v) for c in range(C)]
for c in range(C):
    for _ in range(60):
        lp[c], _, _ = pjrun.sweep_host(f, X[c], v, lp[c], 1.0, 98)
print("burn", time.time()-t0, flush=True)
Es = []; Ws = []; tabs = []; XS=[]
for c in range(C):
    for s in range(n):
        for _ in range(2):
            lp[c], _, _ = pjrun.sweep_host(f, X[c], v, lp[c], 1.0, 98)
        x = X[c]
        E, W = pjrun.host_EW(f, x, v)
        M, slot, _, _ = pj2.build_M(f, x)
        row = []
        for b in range(len(BI)):
            i, j = int(BI[b]), int(BJ[b])
            if x[i] == x[j]:
                continue
            rr = pj2.ratio_M(M, slot, x, i, j) * np.exp(pj3.djast(x, cls, v, i, j))
            y = x.copy(); y[i] = -y[i]; y[j] = -y[j]
            Ey, Wy = pjrun.host_EW(f, y, v)
            row.append((0.5 * rr, Ey, Wy))
        dg = sum(0.25 if x[int(BI[b])] == x[int(BJ[b])] else -0.25 for b in range(len(BI)))
        Es.append(E); Ws.append(W); tabs.append((dg, row, c)); XS.append(x.copy())
    if c % 8 == 7: print("chain", c+1, time.time()-t0, flush=True)
Es = np.array(Es); Ws = np.array(Ws)
m = Es.mean(); w = np.median(Ws)
print("host %.6f  m %.4f w %.4f  n %d  %.0fs" % (m/98, m, w, len(Es), time.time()-t0), flush=True)
# basis: psi, u psi, (v + u^2) psi ; but reweight to the dressed measure needs |F|^2. Use host samples with weights.
# Solve generalized eigenproblem in the span, with weights of the sampling distribution |psi|^2:
# <a|H|b> / <a|b>, where states are B0=psi, B1=u psi, B2=(v+u^2) psi.
# Local representation: coefficient functions g0=1, g1=u, g2=v+u^2.
# Overlap S_ab = <g_a g_b>, H_ab = <g_a * (H B_b)/psi>.
# (H B)/psi for B = g psi is the dressed-like local action. Compute from neighbors:
# (H (g psi))(x)/psi(x) = dg * g(x) + sum 0.5 r * g(y)
def mats(t=None):
    S = len(Es); G = np.zeros((S, 3)); HG = np.zeros((S, 3)); ch = np.zeros(S, int)
    for k, (dg, row, c) in enumerate(tabs):
        u = Es[k] - m; vv = Ws[k] - w
        g = np.array([1.0, u, vv + u*u])
        hg = dg * g
        for h, Ey, Wy in row:
            uy = Ey - m; vy = Wy - w
            hg = hg + h * np.array([1.0, uy, vy + uy*uy])
        G[k] = g; HG[k] = hg; ch[k] = c
    return G, HG, ch
G, HG, ch = mats()
def solve(keep):
    S = G[keep].T @ G[keep]; H = G[keep].T @ HG[keep]; H = (H + H.T)/2
    D = 1/np.sqrt(np.diag(S)); e, U = sl.eigh(H*D*D[:,None], S*D*D[:,None]); return e[0]/98, U[:,0]*D
ev = np.array([c % 2 == 0 for c in ch])
e, p = solve(np.ones(len(ch), bool))
def value(p, keep): return p @ (G[keep].T @ HG[keep]) @ p / (p @ (G[keep].T @ G[keep]) @ p) / 98
held = (value(solve(ev)[1], ~ev) + value(solve(~ev)[1], ev))/2
print("two steps (host-sampled, reweighted) %.6f  held-out %.6f  p %s" % (e, held, p/p[0]), flush=True)
# p multiplies [1, u, v+u^2]; compare with polynomial 1 - t u + s (v + u^2): t = -p1/p0, s = p2/p0
print("t %.4f s %.4f" % (-p[1]/p[0], p[2]/p[0]), flush=True)
# reweighted scan of the dressed expectation
import pickle
rows=[]
for k,(dg,row,c) in enumerate(tabs):
    rows.append((dg,row,c,Es[k],Ws[k]))
def Fr(E,W,t,s):
    u=E-m; vv=W-w; return 1 - t*u + s*(vv+u*u)
def rew(t,s):
    num=0; den=0; vals=[]
    for dg,row,c,E,W in rows:
        F0=Fr(E,W,t,s)
        if F0==0: continue
        tot=dg
        for h,Ey,Wy in row:
            tot += h*Fr(Ey,Wy,t,s)/F0
        wt=F0*F0
        num += wt*tot; den += wt
    return num/den/98
print("scan")
for t in (0.45,0.55,0.62,0.70,0.78,0.90):
    print(" ", t, " ".join("%.4f:%.6f"%(s, rew(t,s)) for s in (0.03,0.05,0.068,0.081,0.10,0.13)))
np.savez(out, E=Es, W=Ws, m=m, w=w, p=p, f=f, vj=v, energy=e, held=held, X=np.array(XS), dg=np.array([q[0] for q in tabs]), ch=np.array([q[2] for q in tabs]), rows=np.array([np.array(q[1]) for q in tabs], dtype=object))

