import numpy as np, sys
sys.path.insert(0, 'src')
import pair
from ed import cluster, hamiltonian
from ansatz import *
Lx, Ly, bc = 4, 4, 'O'
co, b = cluster(Lx, Ly, bc); N = Lx*Ly
st, H = hamiltonian(N, b)
S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
h = hopping(co, b, Lx, Ly, bc, 'pi', 1, 1)
f = np.real(proj_f(h)[0])
c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f))
o, r, e = c.probe(S.astype(np.int32), pair.HOST)
psi = det_amp(f, S, True)
w = np.abs(psi)**2
ok = np.where(w > 1e-8 * w.max())[0]
pos = {int(s): k for k, s in enumerate(st)}
k = ok[5]
s = S[k]
print('cfg', s, 'probe E', o[k,0])
E = 0
for bi_, (i, j) in enumerate(b):
    if s[i] == s[j]:
        E += 0.25; continue
    y = s.copy(); y[i] = -y[i]; y[j] = -y[j]
    kk = pos[sum((1 << q) for q in range(N) if y[q] > 0)]
    ratio = psi[kk] / psi[k]
    E += -0.25 + 0.5 * ratio
    print(i, j, 'ratio', ratio, 'probe r', r[k, bi_])
print('my EL', E)
print('nbonds', len(b))
E = 0; cnt=0
for bi_, (i, j) in enumerate(b):
    if s[i] == s[j]:
        E += 0.25; cnt+=1; continue
    E += -0.25 + 0.5 * r[k, bi_, 0]
print('from probe ratios', E, 'parallel', cnt)
# maybe J array
print('J', np.unique(c.J), len(c.bi))
print('o row', o[k])
