import sys, json, numpy as np, pair, cells
name, tab, js, chains = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
L,M,b,J = cells.cell(name); N=L*M
c = pair.Cell(N,b,J,np.zeros((N,N)))
z = np.load(tab); T = z['T'].astype(float); X = z['X']; tw0 = list(json.load(open(js))['tw']); tws = z['tw']
S = len(X)
bad = (T[...,1] > 1e14) | ~np.isfinite(T).all(-1); T[bad] = T[:, -1:].repeat(T.shape[1], 1)[bad]; T[...,3][bad] = 0
d = (np.where(X[:, c.bi] == X[:, c.bj], 1, -1) * c.J / 4).sum(1)
def F(tw, poly):
    t,m,q,s,w,t1,cc,k = tw
    u = T[...,0]-m; v = T[...,2]-w
    a = 1/(1+(T[...,1]/q)**2 + (v/k)**2); s2 = s/(1+1e-10*(T[...,1]/q)**2)
    G = -t*u + s2*v
    return np.exp(np.clip(a*G, -np.inf, 300)) * (1 + (1-a)*poly*(G + s2*u*u))
def Eloc(tw, poly):
    f = F(tw, poly); g = np.sign(f)
    return d + (T[:,:-1,3]*np.abs(f[:,:-1])/np.maximum(np.abs(f[:,-1:]),1e-300)*g[:,:-1]*g[:,-1:]).sum(1)
# sampling distribution: the tuned state at POLY=1 (scan sampled with guide)
for poly in [1.0, 0.5, 0.4, 0.3]:
    fs = F(tw0, poly); f0 = F(list(tws), 1.0)
    # weight relative to sampled distribution; sampled tw may include guide c, ignore guide
    lw = 2*(np.log(np.abs(fs[:,-1])+1e-300) - np.log(np.abs(f0[:,-1])+1e-300)); lw -= lw.max(); w = np.exp(lw)
    e = Eloc(tw0, poly)
    Er = (w*e).sum()/w.sum()/N; ess = w.sum()**2/(w*w).sum()/S
    ec = e.reshape(chains,-1); wc = w.reshape(chains,-1); ech = (wc*ec).sum(1)/wc.sum(1)/N
    print(name, 'POLY', poly, 'reweighted E/N %.6f(%.6f) ess %.3f unweighted %.6f' % (Er, ech.std(ddof=1)/np.sqrt(chains), ess, e.mean()/N), flush=True)
