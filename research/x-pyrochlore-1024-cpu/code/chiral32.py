import numpy as np, itertools, time
from chiralE import hopping
from lat import pyro
# sample projected Slater on 32 primitive? use cubic 2x2x2 = 128 too big for exact. Use primitive 2x2x2 = 32 by sampling.
# Implement MC in python for complex Slater.

def orbitals(h, n):
    ev, vec = np.linalg.eigh(h)
    return vec[:, :n], ev[n]-ev[n-1], ev

def logdet(U, sites):
    sign, ld = np.linalg.slogdet(U[sites])
    return ld, sign

def amp(U, x):
    up = np.nonzero(x>0)[0]; dn = np.nonzero(x<0)[0]
    lu, su = logdet(U, up); ld, sd = logdet(U, dn)
    return np.exp(lu+ld) * su * sd

def local(U, x, bonds):
    a = amp(U, x)
    if abs(a) < 1e-14:
        return np.nan
    E = 0.0
    for i, j in bonds:
        if x[i] == x[j]:
            E += 0.25
        else:
            y = x.copy(); y[i], y[j] = y[j], y[i]
            E += 0.5 * (amp(U, y) / a).real - 0.25
    return E

def sample(U, bonds, N, seed, chains=8, burn=200, sweeps=40):
    rng = np.random.default_rng(seed)
    xs = []
    for c in range(chains):
        x = np.array([1]*(N//2) + [-1]*(N//2)); rng.shuffle(x)
        xs.append(x)
    # precompute? just do swaps
    Es = []
    for c in range(chains):
        x = xs[c]
        a = amp(U, x)
        tries = 0
        for sw in range(burn + sweeps):
            for _ in range(N):
                ups = np.nonzero(x>0)[0]; dns = np.nonzero(x<0)[0]
                i = rng.choice(ups); j = rng.choice(dns)
                y = x.copy(); y[i], y[j] = y[j], y[i]
                ay = amp(U, y)
                if abs(ay)**2 > rng.random() * abs(a)**2:
                    x, a = y, ay
            if sw >= burn and sw % 2 == 0:
                Es.append(local(U, x, bonds))
        xs[c] = x
    Es = np.array(Es)
    return np.nanmean(Es)/N, np.nanstd(Es)/np.sqrt(np.sum(~np.isnan(Es)))/N*np.sqrt(len(Es))/np.sqrt(len(Es)), np.mean(np.isnan(Es))

if __name__ == '__main__':
    for ext in [(2,2,2)]:
        for name in ['zero','uniform','staggered']:
            for twist in [(0,0,0),(1,1,0),(1,0,0)]:
                h, b = hopping(ext, name, twist)
                N = len(h)
                U, gap, ev = orbitals(h, N//2)
                t=time.time()
                m, s, nan = sample(U, b, N, 3, chains=4, burn=80, sweeps=20)
                print(ext, name, twist, 'gap %.4f' % gap, 'E/N %.5f' % m, 'nan %.3f' % nan, '%.0fs' % (time.time()-t), flush=True)
