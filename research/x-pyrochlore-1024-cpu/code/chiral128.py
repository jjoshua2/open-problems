import numpy as np, time
from chiralE import hopping

def slog(U, sites):
    sign, ld = np.linalg.slogdet(U[sites])
    return ld, sign

def ratio(U, x, y):
    upx = np.nonzero(x>0)[0]; dnx = np.nonzero(x<0)[0]
    upy = np.nonzero(y>0)[0]; dny = np.nonzero(y<0)[0]
    lx, sx = slog(U, upx); mx, tx = slog(U, dnx)
    ly, sy = slog(U, upy); my, ty = slog(U, dny)
    if not np.isfinite(lx+mx) or lx+mx < -1e6:
        return 0j, lx+mx
    r = np.exp((ly+my) - (lx+mx)) * (sy*ty) / (sx*tx)
    return r, lx+mx

def local(U, x, bonds):
    E = 0.0
    for i, j in bonds:
        if x[i] == x[j]:
            E += 0.25
        else:
            y = x.copy(); y[i], y[j] = y[j], y[i]
            r, _ = ratio(U, x, y)
            E += 0.5 * r.real - 0.25
    return E

def sample(U, bonds, N, seed, chains=4, burn=40, sweeps=12):
    rng = np.random.default_rng(seed)
    out = []
    for c in range(chains):
        x = np.array([1]*(N//2) + [-1]*(N//2)); rng.shuffle(x)
        # find non-singular
        for _ in range(200):
            _, lg = ratio(U, x, x)
            if lg > -1e5: break
            rng.shuffle(x)
        for sw in range(burn+sweeps):
            for _ in range(N):
                ups = np.nonzero(x>0)[0]; dns = np.nonzero(x<0)[0]
                i = int(rng.choice(ups)); j = int(rng.choice(dns))
                y = x.copy(); y[i], y[j] = y[j], y[i]
                r, _ = ratio(U, x, y)
                if abs(r)**2 > rng.random():
                    x = y
            if sw >= burn and (sw-burn) % 2 == 0:
                out.append(local(U, x, bonds)/N)
    out = np.array(out)
    return out.mean(), out.std(ddof=1)/np.sqrt(len(out)), len(out)

if __name__ == '__main__':
    import sys
    ext = tuple(map(int, sys.argv[1].split('x')))
    for name in sys.argv[2].split(','):
        for twist in [(0,0,0),(1,1,0),(1,0,0),(1,1,1)]:
            h, b = hopping(ext, name, twist)
            N = len(h)
            ev, vec = np.linalg.eigh(h)
            gap = ev[N//2]-ev[N//2-1]
            U = vec[:, :N//2]
            t=time.time()
            m, s, n = sample(U, b, N, 3)
            print(ext, name, twist, 'gap %.4f' % gap, 'E/N %.5f (%.5f)' % (m, s), 'n', n, '%.0fs' % (time.time()-t), flush=True)
