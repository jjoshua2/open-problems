"""Schmidt spectrum by spin of a saved state, and the best bond sizes for the verifier's cost limit.
spec.py INSTANCE_ID OUTDIR SPEC.npz   (reads OUTDIR/ck and order.npy)"""
import sys, os; iid, out, dst = sys.argv[1:4]
sys.argv = ['cyl.py', 'export', iid, out, 'x']; src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cyl.py')).read().split("from pyblock2.algebra.io import MPSTools\n")[0]; exec(src)
from pyblock2.algebra.io import MPSTools
st, ket = restore(); t0 = time.time()
if ket.dot != 1: ket = d.adjust_mps(ket, dot=1)[0]
for r in (0, N-1): d.align_mps_center(ket, ref=r)
py = MPSTools.from_block2(ket); two = lambda q: (int(q.n), int(q.twos)); T = []
for k, t in enumerate(py.tensors):
    B = []
    for x in t.blocks:
        q = [two(v) for v in x.q_labels]; r = np.asarray(x.reduced)
        if k == 0: r = r.reshape(1, *r.shape); q = [(0, 0)]+q
        elif k == N-1: r = r.reshape(*r.shape, 1); q = q+[(nel, 0)]
        B.append((q[0], q[1], q[2], r[:, 0, :]))
    T.append(B)
C = {(nel, 0): np.eye(1)}; rec = []
for k in range(N-1, 0, -1):
    X = {}
    for a, s, c, r in T[k]: X.setdefault(a, []).append(r @ C[c] * np.sqrt((c[1]+1)/(a[1]+1)))
    C = {}
    for a, l in X.items():
        w2, U = np.linalg.eigh(sum(x @ x.T for x in l)); S = np.sqrt(np.maximum(w2, 0)); C[a] = U*S; rec += [(k, a[0], a[1], v*v) for v in S]
    w = sum((a[1]+1)*(M**2).sum() for a, M in C.items())
    if k in (N-1, N//2, 1): print(k, 'norm', w, flush=True)
np.savez(dst, rec=np.array(rec), order=order); shutil.rmtree(scr, ignore_errors=True); print('done', f'{time.time()-t0:.0f}s')
