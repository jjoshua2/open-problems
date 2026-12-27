"""Fit and test the three cubic correlations that replicated in the discovery split."""
from pathlib import Path
import json, sys
import numpy as np
from sc_triads import grid, groups, N, L
from modes import summary

names = ["ccc_4_6_6", "ccc_8_8_8", "css_8_8_8"]
ks = {key:grid[np.asarray(groups[key])%len(grid)] for key in names}
spin = np.where(np.arange(N)<N//2,1.,-1.)

def columns(x):
    r = x.reshape(-1,N,3)
    f,g,lap = [],[],[]
    for name in names:
        k = ks[name]*(2*np.pi/L)
        k2 = (k*k).sum(2)
        # Each leg carries either charge 1 or spin +/-1. Product of the three
        # spin labels at one electron is 1, including the css channel.
        phi = np.exp(1j*(r @ k.reshape(-1,3).T)).reshape(len(x),N,len(k),3)
        if name.startswith("css"):
            phi[:,:,:,1:] *= spin[None,:,None,None]
        rho = phi.sum(1)
        p = np.abs(rho)**2
        t = rho.prod(2).real
        B = t - p.sum(2) + 2*N
        grad = np.zeros_like(r)
        lapl = -k2.sum(1)*t + 2*(k2*(p-N)).sum(2)
        for a in range(3):
            b,c = (a+1)%3,(a+2)%3
            h = rho[:,:,b]*rho[:,:,c] - 2*rho[:,:,a].conj()
            grad -= (phi[:,:,:,a]*h[:,None,:]).imag @ k[:,a]
            lapl -= 2*np.sum(k[:,b]*k[:,c],axis=1)*p[:,:,a]
        s = N**1.5 * len(k)
        f.append(B.sum(1)/s)
        g.append(grad.reshape(len(x),-1)/s)
        lap.append(lapl.sum(1)/s)
    return np.stack(f,1), np.stack(g,1), np.stack(lap,1)

def train():
    M = np.zeros((3,3))
    vals,energies = [],[]
    for seed in (510253,510254):
        z = np.load(f"51/{seed}.npz")
        x = z['x'].reshape(-1,3*N)
        e = z['e'].ravel()
        energies.append(e-e.mean())
        for start in range(0,len(x),256):
            f,g,_ = columns(x[start:start+256])
            u = g.transpose(0,2,1).reshape(-1,3)
            M += u.T @ u
            vals.append(f)
    f = np.vstack(vals)
    mu = f.mean(0)
    b = 2*(f-mu).T @ np.concatenate(energies)
    a = -np.linalg.solve(M + .1*np.diag(M.diagonal()),b)
    a *= min(1., .15/np.std(f@a))
    spec = dict(features=names, coefficients=a.tolist(), center=float(mu@a), cap=1.,
                fit=[510253,510254],confirmation=[510251,510255])
    print(spec,flush=True)
    Path('closure3-frozen.json').write_text(json.dumps(spec,indent=2)+"\n")

def tilt(x,spec):
    a = np.array(spec["coefficients"])
    f,g,lap = columns(x)
    u = np.tanh(f@a - spec["center"])
    deriv = 1-u*u
    dt = np.einsum('ijk,j->ik',g,a)
    du = deriv[:,None]*dt
    lu = deriv*(lap@a - 2*u*np.sum(dt*dt,axis=1))
    return u,du,lu

def evaluate(seed):
    spec = json.loads(Path("closure3-frozen.json").read_text())
    z = np.load(f"51/{seed}.npz")
    e = z['e']
    x = z['x'].reshape(-1,N*3)
    base = z['g'].reshape(-1,N*3)
    vals = []
    for start in range(0,len(x),256):
        ix = slice(start,start+256)
        u,du,lu = tilt(x[ix],spec)
        cost = .5*np.sum(du**2,axis=1)
        de = -np.sum(base[ix]*du,axis=1) - .5*lu - cost
        vals.append(np.stack([u,cost,de],axis=1))
    u,cost,de = np.vstack(vals).T.reshape(3,*e.shape)
    out = summary(N,e,u,cost,de)
    out.update(seed=seed, burn=int(z['burn']), acceptance=float(z['acc']),
               variant="single" if seed==510255 else "collective", confirm=seed in spec['confirmation'])
    Path(f"{seed}-closure.json").write_text(json.dumps(out,indent=2)+"\n")
    print(out,flush=True)
if __name__ == "__main__":
    for arg in sys.argv[1:]:
        if arg=="train":
            train()
        else:
            evaluate(int(arg))
