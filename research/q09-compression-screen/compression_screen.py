"""Q-09: redesigned compression screen (research only, synthetic controls).

Statistic: for X sampled from a guide, c<1, T_c X = cX (scaled coords),
  B_c(X) = 2[log|Psi(cX)| - log|Psi(X)|] + N*d*log(c).
Identity: if X ~ |Psi|^2 exactly, E[exp(B_c)] = mass of |Psi|^2 in the
compressed box <= 1, hence E[B_c] <= 0 (Jensen). A large positive ensemble
mean B_c therefore certifies missed clustered mass / guide mismatch.
Free-gas reference: B_free = N*d*log(c) exactly; excess = mean B - B_free.
Gate: mean B_c <= max(1.0, 3*SE) for all c in grid (scaling gate), reported
per particle as well. Separate cusp check: numeric pair-factor slope at 0.
"""
import numpy as np

def field(X, width=0.18):
    # X: (M,N,d) in [-.5,.5]; F_i = sum_j MIC(X_i-X_j) exp(-r^2/2w^2)
    diff = X[:, :, None, :] - X[:, None, :, :]
    diff -= np.round(diff)
    r2 = (diff**2).sum(-1)
    kern = np.exp(-r2/(2*width**2))
    np.fill_diagonal(kern[0], 0)  # placeholder, handled below per-sample
    M, N, d = X.shape
    kern[:, range(N), range(N)] = 0.0
    return (diff * kern[..., None]).sum(2)

def logpsi(X, kind, w=2.0, cap=1.0, alpha=1.0, rc=0.3):
    M, N, d = X.shape
    if kind == "free":
        return np.zeros(M)
    if kind in ("uncapped", "capped"):
        F = field(X); f2 = (F**2).sum(-1)  # (M,N)
        if kind == "uncapped":
            return 0.5*w*f2.sum(1)
        return 0.5*w*(cap**2*np.tanh(f2/cap**2)).sum(1)
    if kind == "jastrow":
        diff = X[:, :, None, :] - X[:, None, :, :]; diff -= np.round(diff)
        r = np.sqrt((diff**2).sum(-1))
        iu = np.triu_indices(N, 1)
        return (alpha*r[:, iu[0], iu[1]]*np.exp(-r[:, iu[0], iu[1]]/rc)).sum(1)
    raise ValueError(kind)

def screen(X, kind, cs=(0.95,0.9,0.8,0.7,0.6), **kw):
    M, N, d = X.shape
    base = logpsi(X, kind, **kw); rows=[]
    for c in cs:
        B = 2*(logpsi(c*X, kind, **kw)-base) + N*d*np.log(c)
        mean, se = B.mean(), B.std(ddof=1)/np.sqrt(M)
        rows.append(dict(c=c, mean_B=float(mean), se=float(se),
                         excess_vs_free=float(mean-N*d*np.log(c)),
                         mean_B_per_particle=float(mean/N),
                         gate_pass=bool(mean <= max(1.0, 3*se))))
    return rows

def cusp_slope(alpha, rc=0.3, h=1e-6):
    f = lambda r: alpha*r*np.exp(-r/rc)
    return float((f(h)-f(0))/h)

def mcmc_uncapped(N=26, d=2, steps=40000, seed=1, w=2.0):
    rng=np.random.default_rng(seed); X=rng.uniform(-.5,.5,(1,N,d)); cur=logpsi(X,"uncapped",w=w)[0]
    out=[]
    for s in range(steps):
        i=rng.integers(N); old=X[0,i].copy()
        X[0,i]=((old+rng.normal(0,0.08,d)+.5)%1)-.5
        new=logpsi(X,"uncapped",w=w)[0]
        if np.log(rng.uniform()) < 2*(new-cur): cur=new
        else: X[0,i]=old
        if s>=10000 and s%30==0: out.append(X[0].copy())
    return np.array(out)

if __name__=="__main__":
    rng=np.random.default_rng(20261223)
    for N in (13,26,52):
        X=rng.uniform(-.5,.5,(4000,N,2))
        for kind in ("free","uncapped","capped","jastrow"):
            rows=screen(X,kind)
            print(f"N={N} {kind:9s}", " ".join(f"c{r['c']}:B={r['mean_B']:+.2f}+-{r['se']:.2f}{'P' if r['gate_pass'] else 'F'}" for r in rows))
    Xm=mcmc_uncapped()
    print("uncapped correctly-sampled", [(r['c'],round(r['mean_B'],2),round(r['se'],2),r['gate_pass']) for r in screen(Xm,"uncapped")])
    for name,alpha,exact in [("singlet 2D slope rs/(d-1), rs=1",1.0,1.0),("triplet 2D slope rs/(d+1), rs=1",1/3,1/3),("wrong slope",0.6,1.0)]:
        s=cusp_slope(alpha); print(f"cusp {name}: measured {s:.6f} exact {exact:.6f} pass={abs(s-exact)<1e-3}")
