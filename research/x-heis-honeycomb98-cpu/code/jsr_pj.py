"""SR of the spin Jastrow on top of a trained pair table. python jsr_pj.py host.npz out.npz seed steps"""
import sys, time, numpy as np, pj, pjrun
host, out, seed, steps = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
f = np.ascontiguousarray(np.load(host)["f"]); cls = pjrun.CLS; K = int(cls.max()+1)
rng = np.random.default_rng(seed); np.random.seed(seed)
C = 32
X = np.array([rng.permutation(np.repeat([1, -1], 49)) for _ in range(C)], np.int8)
v = np.zeros(K)
if len(sys.argv) > 5: v = np.load(sys.argv[5])["vj"].copy()
IU = np.triu_indices(98, 1); fc = cls[IU]
def feats(x):
    p = x[IU[0]] * x[IU[1]]; o = np.zeros(K); np.add.at(o, fc, p); return o
lp = [pj.slogdet(f, X[c])[1] + pj.jast(X[c], cls, v) for c in range(C)]
sg = [1.0]*C
hist=[]; t0=time.time()
for it in range(steps):
    Es=[]; Os=[]
    for c in range(C):
        for _ in range(40 if it==0 else 2):
            lp[c], sg[c], a = pjrun.sweep_host(f, X[c], v, lp[c], sg[c], 98)
        for s in range(4):
            lp[c], sg[c], a = pjrun.sweep_host(f, X[c], v, lp[c], sg[c], 98)
            Es.append(pjrun.host_EW(f, X[c], v)[0]); Os.append(feats(X[c].astype(float)))
    E=np.array(Es); O=np.array(Os)
    med=np.median(E); ok=np.isfinite(E)&(np.abs(E-med)<20*np.median(np.abs(E-med))+1e-9)
    Oc=O[ok]-O[ok].mean(0); ec=E[ok]-E[ok].mean()
    g=Oc.T@ec/len(ec); A=Oc.T@Oc/len(ec); d=np.sqrt(np.diag(A))+1e-8
    dv=-0.04*np.linalg.solve(A/d/d[:,None]+1e-2*np.eye(K), g/d)/d
    dv=np.clip(dv,-0.03,0.03); v=v+dv
    hist.append(E[ok].mean()/98)
    print(f"step {it+1}: E/N {np.mean(hist[-5:]):.6f} se {E[ok].std()/np.sqrt(len(E[ok]))/98:.2e} var/N {E[ok].var()/98:.4f} {time.time()-t0:.0f}s", flush=True)
    np.savez(out, vj=v, f=f, hist=np.array(hist), X=X)
print("done", out, flush=True)
