"""Build the verifier's MPS file from the packed multiplet blocks. Needs only numpy and h5py (3.16.0, as the verifier).
python build.py PACKED_DIR OUT.h5 [EXPECTED_SHA256]"""
import sys, os, json, time, hashlib, numpy as np, h5py
from math import sqrt
from functools import lru_cache
src, fout = sys.argv[1:3]; want = sys.argv[3] if len(sys.argv) > 3 else None
M = json.load(open(f'{src}/meta.json')); N, nel = M['N'], M['electrons']; dp = {'electron': 4, 'spin-half': 2}[M['basis']]
blocks = [[] for _ in range(N)]
for p in range(M['parts']):
    z = np.load(f'{src}/part{p}.npz')
    for key in z.files:
        k, n, a, ja, s, js, c, jc = map(int, key.split('_')); blocks[k].append((n, (a, ja), (s, js), (c, jc), z[key]))
@lru_cache(None)
def cg(j1, m1, m2, J):                                     # <j1 m1; 1/2 m2 | J m1+m2>, doubled arguments
    M = m1+m2
    if abs(M) > J: return 0.
    a = j1/2; m = M/2
    if J == j1+1: return sqrt((a+.5+(m if m2 > 0 else -m))/(2*a+1))
    return (-1 if m2 > 0 else 1)*sqrt((a+.5+(-m if m2 > 0 else m))/(2*a+1))
phys = {(0, 0): ((0, 0),), (1, 1): ((1, 1), (2, -1)) if dp == 4 else ((0, 1), (1, -1))}   # local index and doubled S^z
t0 = time.time(); left = {(0, 0): (0, 1)}; chil = 1; tmp = fout+'.tmp'; dims = [1]
with h5py.File(tmp, 'w') as h:
    h.attrs.update(format='qmbl-mps', format_version=1, local_basis=M['basis'], n_sites=N, instance_id=M['instance_id'], energy=float.fromhex(M['energy']), producer='block2 (SU(2) DMRG), expanded with Clebsch-Gordan coefficients')
    h['site_order'] = np.array(M['order'], dtype=np.int64); g = h.create_group('tensors')
    for k in range(N):
        B = [b[1:] for b in sorted(blocks[k], key=lambda b: b[0])]; sizes = {}
        for a, s, c, r in B: assert sizes.setdefault(c, r.shape[1]) == r.shape[1]
        right = {}; o = 0
        for c in sorted(sizes): right[c] = (o, sizes[c]); o += sizes[c]*(c[1]+1)
        X = np.zeros((chil, dp, o))
        for a, s, c, r in B:
            la, na = left[a]; lc, nc = right[c]; assert r.shape == (na, nc), (k, a, c, r.shape)
            for u, m1 in enumerate(range(-a[1], a[1]+1, 2)):
                for i, m2 in phys[s]:
                    v = cg(a[1], m1, m2, c[1]) if s[0] else 1.
                    if v: w = (m1+m2+c[1])//2; X[la+u*na:la+(u+1)*na, i, lc+w*nc:lc+(w+1)*nc] = v*r
        g.create_dataset(str(k), data=X, chunks=(min(256, X.shape[0]), dp, min(256, X.shape[2])), compression='gzip', compression_opts=4, shuffle=True)
        dims.append(o); left, chil = right, o
os.replace(tmp, fout); h = hashlib.sha256()
with open(fout, 'rb') as f:
    while c := f.read(1 << 24): h.update(c)
print(fout, f'{os.path.getsize(fout)/1e6:.1f} MB, largest bond {max(dims)}, sha256', h.hexdigest(), f'{time.time()-t0:.0f} s'); json.dump(dims, open(f'{src}/dims.json', 'w'))
if want and want != h.hexdigest(): sys.exit('The file differs from the scored one. Use h5py 3.16.0.')
