"""Residual-directed fixed-node amplitude changes. All energy units Ha total until reporting."""
from itertools import product
from pathlib import Path
import json
import numpy as np

def setup(pr):
    inst = json.loads((Path(str(pr))/"instance.json").read_text())
    n = inst['n_sites']
    d = 2 if pr == 39 else 3
    r = inst["params"]["rs"]
    L = r * ((np.pi if d==2 else 4*np.pi/3)*n)**(1/d)
    return n, d, r, L

def shells(pr):
    n, d, r, L = setup(pr)
    limit = 40 if d==2 else 14
    m = int(np.sqrt(limit))
    q = np.array([h for h in product(range(-m,m+1), repeat=d)
                  if h>(0,)*d and sum(t*t for t in h)<=limit])
    m2 = (q*q).sum(1)
    return [(int(a), q[m2==a]*(2*np.pi/L)) for a in np.unique(m2)]

def modes(pr, x, powers=True, selected=None):
    """f, gradient and Laplacian with all mode averages over each +/- half star."""
    n, d, r, L = setup(pr)
    z = x.reshape(-1,n,d)
    names, f, g, lap = [], [], [], []
    def add(name, val, grad, lapl):
        if selected is not None and name not in selected:
            return
        names.append(name)
        f.append(val)
        g.append(grad.reshape(len(z),-1))
        lap.append(lapl)
    for a, k in shells(pr):
        if selected is not None and all(int(name.split('_')[-1])!=a for name in selected):
            continue
        q = z @ k.T
        c0, s0 = np.cos(q), np.sin(q)
        k2 = k[0] @ k[0]
        pre = {}
        for kind in (['c'] if d==2 else ['c','s']):
            c, s = c0, s0
            if kind == 's':
                spin = np.where(np.arange(n) < n//2, 1., -1.)[:,None]
                c,s = c*spin, s*spin
            A,B = c.sum(1), s.sum(1)
            power = (A*A+B*B)/n
            grad = (c*B[:,None]-s*A[:,None])*(2/n)
            lapl = -2*k2*(power-1.)
            pre[kind] = power, grad, lapl
            add(f"{kind}_{a}", power.mean(1), grad @ k / len(k), lapl.mean(1))
        if powers:
            for t,u in ([('c','c')] if d==2 else [('c','c'),('s','s'),('c','s')]):
                v, dv, lv = pre[t]
                w, dw, lw = pre[u]
                add(f"{t}{u}_{a}", (v*w).mean(1), (dv*w[:,None]+dw*v[:,None]) @ k / len(k),
                    (v*lw + w*lv + 2*k2*(dv*dw).sum(1)).mean(1))
    return names, np.stack(f,axis=1), np.stack(g,axis=1), np.stack(lap,axis=1)

def fit(pr, seed, powers=True):
    z = np.load(f"{pr}/{seed}.npz")
    x, e = z["x"], z["e"]
    n = setup(pr)[0]
    E = e.ravel()
    vals = []
    metric = 0
    for y in np.array_split(x.reshape(len(E),-1), len(E)//128):
        names,f,g,lap = modes(pr,y,powers)
        vals.append(f)
        m = g.transpose(0,2,1).reshape(-1,len(names))
        metric += m.T @ m
    metric /= len(E)
    f = np.vstack(vals)
    means = f.mean(0)
    f -= means
    a = 2*(f*(E-E.mean())[:,None]).reshape(len(e),-1,len(names)).mean(1)
    grad, se = a.mean(0), a.std(0,ddof=1)/np.sqrt(len(a))
    delta = -.5*grad**2/metric.diagonal()*1e6/n
    ratio = np.abs(grad/se)
    print("Discovery",pr,seed,len(E),"sigma E",E.std()*1e6/n)
    for i in np.argsort(-ratio)[:10]:
        print("%8s %+.2f +/- %.2f   z=%+.2f   predicted %.3f"%(names[i],grad[i]*1e6/n,se[i]*1e6/n,grad[i]/se[i],delta[i]))
    return names, f, metric, grad, se, means

def evaluate(pr, seed, candidate):
    z = np.load(f"{pr}/{seed}.npz")
    x, e = z["x"], z["e"]
    n = setup(pr)[0]
    base = z['g'].reshape(e.size,-1)
    vals = []
    for start in range(0, e.size, 128):
        block = slice(start,start+128)
        names,f,g,lap = modes(pr,x.reshape(e.size,-1)[block],selected=candidate)
        assert set(names) == set(candidate)
        a = np.array([candidate[h] for h in names])
        du = np.einsum('ijk,j->ik',g,a)
        grad2 = (du*du).sum(1)
        # Two unbiased population identities. Neither reuses fitted energies for testing.
        de = -np.sum(du*base[block],1) - .5*(lap @ a + grad2)
        vals.append(np.stack([f@a, .5*grad2, de],axis=1))
    u, cost, de = np.vstack(vals).T.reshape(3,*e.shape)
    return summary(n,e,u,cost,de)

def summary(n,e,u,cost,de):
    raw = np.exp(2*(u-u.max()))
    w = raw/raw.mean()
    scale = 1e6/n
    def estimate(v):
        # Influence of the ratio numerator and denominator and correlated base.
        e_new = (v*w).mean()
        infl = (w*(v-e_new) - (e-e.mean())).mean(1)
        return dict(delta=float((e_new-e.mean())*scale),se=float(infl.std(ddof=1)*scale/np.sqrt(len(infl))))
    return dict(chains=len(e), draws=e.shape[1], weight_fraction=float(1/(w*w).mean()),
                sd_logpsi=float(u.std()), max_weight=float(w.max()),
                dirichlet=estimate(e+cost), direct=estimate(e+de),
                mean_cost=float((w*cost).mean()*scale))

if __name__=="__main__":
    for pr,seed in [(39,390251), (51,510253)]:
        fit(pr,seed)
