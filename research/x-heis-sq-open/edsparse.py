import numpy as np, subprocess, resource
from scipy.sparse import csr_matrix
L = 4; N = L*L
B = []
for x in range(L):
    for y in range(L):
        i = x*L + y
        if x+1 < L: B.append((i, (x+1)*L + y))
        if y+1 < L: B.append((i, x*L + y + 1))
states = [s for s in range(1 << N) if bin(s).count("1") == N//2]
idx = {s: k for k, s in enumerate(states)}
D = len(states)
rows, cols, vals = [], [], []
for k, s in enumerate(states):
    dg = 0.0
    for i, j in B:
        si = 1 if s >> i & 1 else -1
        sj = 1 if s >> j & 1 else -1
        dg += 0.25*si*sj
        if si != sj:
            rows.append(idx[s ^ (1 << i) ^ (1 << j)]); cols.append(k); vals.append(0.5)
    rows.append(k); cols.append(k); vals.append(dg)
H = csr_matrix((vals, (rows, cols)), shape=(D, D))
# ground energy by Lanczos-free power? use scipy eigsh
from scipy.sparse.linalg import eigsh
w = eigsh(H, k=1, which='SA', return_eigenvectors=False)
print("bonds", len(B), "ED gs/site", w[0]/N)

lines = open('p4.txt').read().split('\n')
hdr = lines[0].split(); RC, DC = int(hdr[1]), int(hdr[2])
mp = {}
for ln in lines[2:]:
    if not ln.strip(): continue
    t = ln.split(); mp[(int(t[0]),int(t[1]),int(t[2]),int(t[3]),int(t[4]))] = float(t[5])
def siteclass(i):
    x, y = i // L, i % L
    dxe, dye = min(x, L-1-x), min(y, L-1-y)
    a, b = min(dxe, dye), max(dxe, dye)
    return min(a, DC)*(DC+1) + min(b, DC)
V = np.zeros((N, N))
for i in range(N):
    for j in range(i+1, N):
        dx, dy = abs(i//L - j//L), abs(i%L - j%L)
        a, b = min(dx, dy), max(dx, dy)
        if max(dx, dy) <= RC:
            q1, q2 = siteclass(i), siteclass(j)
            key = (1, a, b, min(q1, q2), max(q1, q2))
        else:
            key = (0, a, b, 0, 0)
        V[i, j] = V[j, i] = mp[key]
spins = np.array([[1 if s >> i & 1 else -1 for i in range(N)] for s in states], dtype=float)
J = 0.5*np.einsum('ki,ij,kj->k', spins, V, spins)
subA = np.array([((i//L + i%L) & 1) == 0 for i in range(N)])
ndownA = ((spins[:, subA] < 0)).sum(1)
sgn = np.where(ndownA & 1, -1.0, 1.0)
psi = sgn*np.exp(J)
Hp = H @ psi
H2p = H @ Hp
E0 = Hp/psi
Q = H2p/psi - E0**2
cfgs = np.fromfile('ed_cfg.bin', dtype=np.int8).reshape(-1, N)
def kk(sp): return idx[sum((1 << i) for i in range(N) if sp[i] > 0)]
def parse(txt):
    rows = []
    for ln in txt.strip().split('\n'):
        t = ln.split()
        rows.append(dict(lp=float(t[2]), im=float(t[3]), el=float(t[5]), E0=float(t[7]), Q=float(t[9])))
    return rows
def run(order, c1, c2, m, w):
    out = subprocess.run(['./heis','dump','4','--in','p4.txt','--configs','ed_cfg.bin','--order',str(order),'--c1',str(c1),'--c2',str(c2),'--m',str(m),'--w',str(w)], capture_output=True, text=True).stdout
    return parse(out)
rows = run(0, 0, 0, 0, 0)
md = 0
for r, sp in zip(rows, cfgs):
    k = kk(sp)
    md = max(md, abs(r['lp'] - J[k]), abs(r['el'] - E0[k]))
    assert (-1 if abs(r['im']) > 1 else 1) == sgn[k]
print('base max diff', md)
for order, c1, c2, m, w in [(1, 0.3, 0, -2.0, 0), (1, -0.4, 0, -7.0, 0), (2, 0.2, 0.05, -2.0, 1.0), (2, -0.3, -0.02, -7.5, 0.5)]:
    g = 1 + c1*(E0 - m) + (c2*(Q - w) if order == 2 else 0)
    Psi = g*psi
    El = (H @ Psi)/Psi
    rows = run(order, c1, c2, m, w)
    md = 0; sm = 0
    for r, sp in zip(rows, cfgs):
        k = kk(sp)
        md = max(md, abs(r['lp'] - (J[k] + np.log(abs(g[k])))), abs(r['el'] - El[k]), (abs(r['Q'] - Q[k]) if order == 2 else 0))
        if (-1 if abs(r['im']) > 1 else 1) != sgn[k]*(1 if g[k] > 0 else -1): sm += 1
    print('order', order, c1, c2, 'max diff', md, 'sign mismatches', sm)
    if md > 1e-9:
        for r, sp in list(zip(rows, cfgs))[:4]:
            k = kk(sp)
            print('   cpp', r, 'py lp', J[k]+np.log(abs(g[k])), 'py el', El[k], 'Q', Q[k], 'E0', E0[k], 'g', g[k])
print('base var', psi @ Hp/(psi @ psi)/N)
print('peak rss MB', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
