import numpy as np, sys
from read_dump import read
from expand import expand
from collections import defaultdict
K, occ, V = read(sys.argv[1]); rs = float(sys.argv[2]); thr = float(sys.argv[3])
c = V[rs]; D, cd = expand(K, occ, c, thr)
print('dets', len(D), 'norm', (cd*cd).sum(), flush=True)
n2 = (K**2).sum(1); M = len(K)
N=7; L = (4*np.pi*N/3)**(1/3); G2 = (2*np.pi/L)**2
Dl = [tuple(d) for d in D.tolist()]
idx = {d: i for i, d in enumerate(Dl)}
pairs = defaultdict(list)
for a in range(M):
    for b in range(a+1, M):
        pairs[tuple((K[a]+K[b]).tolist())].append((a,b))
def coul(a, cc):
    d2 = int(((K[a]-K[cc])**2).sum()); return 0.0 if d2 == 0 else 1.0/(np.pi*L*d2)
Hc = np.zeros(len(D))
for i, d in enumerate(Dl):
    os_ = set(d); acc = 0.5*G2*n2[list(d)].sum()
    for ai in range(7):
        for bi in range(ai+1, 7):
            a, b = d[ai], d[bi]
            for (q0, q1) in pairs[tuple((K[a]+K[b]).tolist())]:
                m = coul(a, q0) - coul(b, q0)
                if q0 == a and q1 == b: acc += m; continue
                if q0 in os_ or q1 in os_: continue
                lst = [x for x in d if x != a and x != b]; sg = 1
                for q in (q0, q1):
                    pos = sum(1 for x in lst if x < q); lst.insert(pos, q); sg *= (-1)**(len(lst)-1-pos)
                j = idx.get(tuple(lst))
                if j is not None: acc += sg*m*cd[j]/cd[i] if cd[i] != 0 else 0
    Hc[i] = acc
E = (cd*cd*Hc).sum()/(cd@cd)
mad = -2.8372974794806 / L
print('E/N', E/N + mad/2/rs)
