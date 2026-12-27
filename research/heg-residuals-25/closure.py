"""Capped correction using a closed three-wave correlation in the 21-electron cell."""
from pathlib import Path
import json, sys
import numpy as np
from modes import setup, modes, summary
from triangles import orbits

n,d,rs,L = setup(39)
tri = np.array(orbits()[(20,(20,25,25))])
# Keep one of each conjugate pair. Both signs give the same real observable.
tri = np.array([h for h in tri if tuple(h[0]) < tuple(-h[2])])
k = tri * (2*np.pi/L)
k2 = (k*k).sum(2)
keys = ['c_16','c_18','c_20','c_25','c_26','c_29']
def columns(x):
    names, f, g, lap = modes(39, x, False, selected=keys)
    assert names == keys
    r = x.reshape(-1,n,d)
    phi = np.exp(1j*(r @ k.reshape(-1,2).T)).reshape(len(x),n,len(k),3)
    rho = phi.sum(1)
    p = np.abs(rho)**2
    t = rho.prod(2).real
    B = t - p.sum(2) + 2*n
    grad = np.zeros_like(r)
    lapl = -k2.sum(1)*t + 2*(k2*(p-n)).sum(2)
    for a in range(3):
        b,c = (a+1)%3,(a+2)%3
        h = rho[:,:,b]*rho[:,:,c] - 2*rho[:,:,a].conj()
        grad -= (phi[:,:,:,a]*h[:,None,:]).imag @ k[:,a]
        # k_b + k_c = -k_a.
        lapl -= 2*np.sum(k[:,b]*k[:,c],axis=1)*p[:,:,a]
    s = n**1.5 * len(k)
    return (np.column_stack([f,B.sum(1)/s]), np.concatenate([g,grad.reshape(len(x),1,-1)/s],axis=1),
            np.column_stack([lap, lapl.sum(1)/s]))

def blocks(x):
    for i in range(0,len(x),256):
        yield slice(i,i+256), columns(x[i:i+256])

def train():
    z = np.load("39/390251.npz")
    x = z["x"].reshape(-1,n*d)
    e = z["e"].ravel()
    matrix = np.zeros((7,7))
    vals = []
    for _,(f,g,_) in blocks(x):
        u = g.transpose(0,2,1).reshape(-1,7)
        matrix += u.T @ u
        vals.append(f)
    f = np.vstack(vals)
    mu = f.mean(0)
    b = 2*(f-mu).T @ (e-e.mean())
    a = -np.linalg.solve(matrix+.1*np.diag(matrix.diagonal()),b)
    a *= min(1,.15/np.std(f@a))
    spec = dict(features=keys+["distinct_20_25_25"],triangles=tri.tolist(),
                coefficients=a.tolist(), center=float(mu@a), cap=1., fit=390251,
                exploratory=[390251,390252], confirmation=[390253,390254])
    print(spec)
    Path('closure-frozen.json').write_text(json.dumps(spec,indent=2)+"\n")

def tilt(x, spec):
    a = np.array(spec["coefficients"])
    f,g,lap = columns(x)
    t = f@a - spec["center"]
    cap = spec["cap"]
    u = cap*np.tanh(t/cap)
    deriv = 1-(u/cap)**2
    dt = np.einsum('ijk,j->ik',g,a)
    du = deriv[:,None]*dt
    lu = deriv*(lap@a - 2*u/cap**2*np.sum(dt*dt,axis=1))
    return u, du, lu

def evaluate(seed):
    spec = json.loads(Path("closure-frozen.json").read_text())
    z = np.load(f"39/{seed}.npz")
    e = z['e']
    x = z['x'].reshape(-1,n*d)
    base = z['g'].reshape(-1,n*d)
    vals = []
    prev = json.loads(Path("39-frozen.json").read_text())["candidates"]["primary"]
    a6 = np.asarray([prev[name] for name in keys])
    for start in range(0,len(x),256):
        ix = slice(start,start+256)
        u,du,lu = tilt(x[ix],spec)
        cost = .5*np.sum(du**2,axis=1)
        de = -np.sum(base[ix]*du,axis=1) - .5*lu - cost
        _,f,g,_ = modes(39,x[ix],False,selected=keys)
        old = f @ a6
        old_cost = .5*np.sum(np.einsum('ijk,j->ik',g,a6)**2,axis=1)
        vals.append(np.stack([u,cost,de,old,old_cost],axis=1))
    u,cost,de,old,old_cost = np.vstack(vals).T.reshape(5,*e.shape)
    out = summary(n,e,u,cost,de)
    def influence(t,penalty):
        w = np.exp(2*(t-t.max()))
        w /= w.mean()
        val = (w*(e+penalty)).mean()
        return val,w*(e+penalty-val)
    new, a = influence(u,cost)
    last, b = influence(old,old_cost)
    out['vs_six'] = dict(delta=float((new-last)*1e6/n),se=float((a-b).mean(1).std(ddof=1)*1e6/n/np.sqrt(len(e))))
    out.update(seed=seed, burn=int(z['burn']), acceptance=float(z['acc']),
               variant="single" if seed==390253 else "collective", confirm=seed in spec['confirmation'])
    Path(f"{seed}-closure.json").write_text(json.dumps(out,indent=2)+"\n")
    print(out,flush=True)
if __name__ == "__main__":
    for arg in sys.argv[1:]:
        if arg=="train":
            train()
        else:
            evaluate(int(arg))
