import sys, os, time, json
import numpy as np
sys.path.insert(0, 'host/research/hubbard-backflow')
import cbf

L, lx, ly, U = 192, 6, 32, 8.0
def site(a, c): return (a % lx) * ly + c % ly
nn = np.array([[site(i//ly, i % ly+1), site(i//ly, i % ly-1),
                site(i//ly+1, i % ly), site(i//ly-1, i % ly)] for i in range(L)])

p = dict(np.load('host/research/hubbard-backflow/entry/6x32/state.npz'))
g = cbf.Geo(6, 32, 4, 0, 4)
st = cbf.State(g, 168, p['Phi'], p['b'], **{k: p[k] for k in cbf.KEYS[2:]})
z = np.load('host/research/hubbard-backflow/entry/6x32/configs.npz')
x = z['x'].astype(int)
conf = (x[:, L:] + 2*x[:, :L]).astype(np.int8)   # code: up + 2*down

def connections(c):
    """all hop-connected configs, H matrix elements (hop part), for code config c"""
    occ = np.stack([c & 1, c >> 1])              # up, down
    out_c, out_h = [], []
    flat = occ.ravel()
    for t in range(2):
        for i in range(L):
            if not occ[t, i]:
                continue
            for j in nn[i]:
                if occ[t, j]:
                    continue
                a, b = t*L+i, t*L+int(j)
                lo, hi = min(a, b), max(a, b)
                par = int(flat[lo+1:hi].sum()) % 2
                cc = c.copy()
                cc[i] -= (1 << t); cc[j] += (1 << t)
                out_c.append(cc); out_h.append(-((-1) ** par))
    return np.array(out_c, np.int8), np.array(out_h, float)

os.makedirs('gain', exist_ok=True)
for idx in range(len(conf)):
    fn = f'gain/cfg{idx:03d}.npz'
    if os.path.exists(fn):
        continue
    t0 = time.time()
    cc, h = connections(conf[idx])
    e, l, sg, _, bad = st.evaluate(cc)
    e0, l0, sg0, _, _ = st.evaluate(conf[idx:idx+1])
    r = sg * sg0[0] * np.exp(l - l0[0])
    ndouble = int((conf[idx] == 3).sum())
    eloc_check = U*ndouble + float(h @ r)
    np.savez(fn, h=h, r=r, eloc_conn=e, eloc0=e0[0], logpsi0=l0[0],
             sg0=sg0[0], ndouble=ndouble, eloc_check=eloc_check, bad=bad)
    print(idx, 'nconn', len(h), 'eloc', e0[0], 'check', eloc_check,
          'dt', round(time.time()-t0, 1), flush=True)
print('done')
