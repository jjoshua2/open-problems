"""Pack a DMRG state and the Hamiltonian's matrix product operator into the parameter file of hchain_mps.py.
usage: pack.py INSTANCE.json DMRGDIR TAG OUT.msgpack [MPO cutoff] [drop: smallest MPS block weight kept]"""
import sys, json, os, numpy as np, tempfile, flax
sys.path.insert(0, os.environ['QMBL_VERIFIER'])
from qrec_verify import chem
from pyblock2.driver.core import DMRGDriver, SymmetryTypes, MPOAlgorithmTypes
from pyblock2.algebra.io import MPSTools, MPOTools
f, out, tag, dst = sys.argv[1:5]
cut = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-10
inst = json.load(open(f)); I = chem.integrals(inst); n = N = I['n_orb']
q = lambda l: (int(l.n), int(l.twos))
S = {(0, 0): 0, (1, 1): 1, (1, -1): 2, (2, 0): 3}
d = DMRGDriver(scratch=out+'/tmp', symm_type=SymmetryTypes.SU2, n_threads=2, stack_mem=2 << 30)
d.initialize_system(n_sites=n, n_elec=N, spin=0)
ket = d.load_mps(tag=tag, nroots=1); ket = d.copy_mps(ket, tag='X'+tag)
if ket.dot != 1: ket = d.adjust_mps(ket, dot=1)[0]
z = d.mps_change_to_sz(ket, 'Z'+tag)
P = MPSTools.from_block2(z)
B = []                                                     # per site: (s, left sector) -> matrix
for i, t in enumerate(P.tensors):
    b = {}
    for x in t.blocks:
        a = np.asarray(x.reduced); lab = [q(l) for l in x.q_labels]
        if i == 0 and a.ndim == 2: lab, a = [(0, 0)] + lab, a[None]
        elif i == n-1 and a.ndim == 2: a = a[..., None]
        b[S[lab[1]], lab[0]] = a[:, 0, :]
    B.append(b)
dims = [dict() for _ in range(n+1)]
for i, b in enumerate(B):
    for (s, l), a in b.items(): dims[i][l] = a.shape[0]
NMAX, ZMAX = 7, 10                                         # charge sectors kept: |N_left - bond| and |N_up - N_dn| at most
keep = lambda i, l: abs(l[0]-i) <= NMAX and abs(l[1]) <= ZMAX
right = lambda s, l: (l[0]+(0, 1, 1, 2)[s], l[1]+(0, 1, -1, 0)[s])
B = [{(s, l): a for (s, l), a in b.items() if keep(i, l) and keep(i+1, right(s, l))} for i, b in enumerate(B)]
blocks = [(i, s, l, a) for i, b in enumerate(B) for (s, l), a in sorted(b.items())]
D = -(-max(max(a.shape) for *_, a in blocks) // 8) * 8          # whole vector registers: twice as fast
noff = max(abs(l[0]-i) for i, s, l, a in blocks); zoff = max(abs(l[1]) for i, s, l, a in blocks)
size = lambda d: sum(d*d if max(a.shape) <= d else D*D for *_, a in blocks)
d = min(range(4, D, 4), key=size)                             # blocks up to d x d are stored apart, to save space
big = [x for x in blocks if max(x[3].shape) > d]; small = [x for x in blocks if max(x[3].shape) <= d]
AB, AS = np.zeros((len(big)+1, D, D)), np.zeros((len(small)+1, d, d))       # the last row is zero
at = np.empty((2, n, 2*noff+1, 2*zoff+1, 4), np.int32); at[0], at[1] = len(big), len(small)
for k, (X, T) in enumerate(((big, AB), (small, AS))):
    for r, (i, s, l, a) in enumerate(X): T[r, :a.shape[0], :a.shape[1]] = a; at[k, i, l[0]-i+noff, l[1]+zoff, s] = r
print(inst['instance_id'], 'largest block', D, 'small', d, 'charges', noff, 'spins', zoff, 'blocks', len(big), len(small),
      'numbers', sum(a.size for *_, a in blocks), 'MB', (AB.nbytes+AS.nbytes)/1e6, flush=True)
# ---- the operator
d = DMRGDriver(scratch=out+'/tmpo', symm_type=SymmetryTypes.SZ, n_threads=2, stack_mem=2 << 30)
d.initialize_system(n_sites=n, n_elec=N, spin=0)
mpo = d.get_qc_mpo(h1e=I['h'], g2e=I['eri'], ecore=I['e_nuc'], iprint=0, integral_cutoff=1e-12, cutoff=cut,
                   algo_type=getattr(MPOAlgorithmTypes, os.environ.get("MPOA", "FastBlockedDisjointSVD")), add_ident=False)
T = MPOTools.from_block2(mpo.prim_mpo if hasattr(mpo, "prim_mpo") else mpo).tensors
G = [(0, 0), (1, 1), (1, -1), (-1, 1), (-1, -1), (2, 0), (2, 2), (2, -2), (-2, 0), (-2, 2), (-2, -2), (0, 2), (0, -2)]
wm = 0; WB = []; wd = {}
for i, t in enumerate(T):
    w = []
    for x in t.blocks:
        a = np.asarray(x.reduced); lab = [q(l) for l in x.q_labels]
        if i == 0: lab, a = [(0, 0)] + lab, a[None]
        elif i == n-1: lab, a = lab + [(0, 0)], a[..., None]
        w.append((G.index(lab[0]), S[lab[1]], S[lab[2]], G.index(lab[3]), a[:, 0, 0, :])); wm = max(wm, *a[:, 0, 0, :].shape)
        wd[G.index(lab[0])] = max(wd.get(G.index(lab[0]), 0), a.shape[0])
    WB.append(w)
w0 = max(max(m.shape[0] for w in WB for gl, *_, m in w if gl == 0), max(m.shape[1] for w in WB for *_, gr, m in w if gr == 0))
w1 = max([m.shape[0] for w in WB for gl, *_, m in w if gl] + [m.shape[1] for w in WB for *_, gr, m in w if gr])
# four parts of the operator, by neutral (0) or charged (1) left and right bond: rows of w_left x w_right matrices
row = {}
for w in WB:
    for gl, a, b, gr, m in w: r = row.setdefault((min(gl, 1), min(gr, 1)), {}); r.setdefault((a, b, gr), len(r))
tree = {'AB': AB, 'AS': AS, 'at': at, 'e0': np.array(float(mpo.const_e))}
assert abs(tree['e0'] - I['e_nuc']) < 1e-9
for (l, r), t in sorted(row.items()):
    tree[f'W{l}{r}'] = np.zeros((n, len(t)+1, (w0, w1)[l], (w0, w1)[r]))
    tree[f'row{l}{r}'] = np.full((4, 4, len(G)), len(t), np.int32)       # [bra s, ket s, right charge]; last row: zero
    for k, v in t.items(): tree[f'row{l}{r}'][k] = v
for i, w in enumerate(WB):
    for gl, a, b, gr, m in w:
        l, r = min(gl, 1), min(gr, 1); tree[f'W{l}{r}'][i, row[l, r][a, b, gr], :m.shape[0], :m.shape[1]] = m
print('operator: neutral', w0, 'charged', w1, 'MB', sum(v.nbytes for k, v in tree.items() if k[0] == 'W')/1e6)
open(dst, 'wb').write(flax.serialization.msgpack_serialize({'params': tree}))

if len(sys.argv) > 6:                                      # the same blocks for fastkernel.cpp (our own measurements)
    I4 = lambda *v: np.array(v, '<i4').tobytes()
    with open(sys.argv[6], 'wb') as fh:
        fh.write(I4(n) + np.array([float(mpo.const_e)], '<f8').tobytes())
        for i in range(n):
            fh.write(I4(len(B[i])))
            for (s, l), a in B[i].items(): fh.write(I4(s, *l, *a.shape) + np.ascontiguousarray(a, '<f8').tobytes())
            # blocks of one (left charge, bra s, ket s) all have the same right charge
            fh.write(I4(len(WB[i])))
            for gl, a, b, gr, m in WB[i]: fh.write(I4(gl, a, b, *m.shape) + np.ascontiguousarray(m, '<f8').tobytes())
