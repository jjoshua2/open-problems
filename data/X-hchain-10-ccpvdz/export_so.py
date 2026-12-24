"""Export a DMRG state (SU(2) x mirror) as a spin-orbital chain up_0 dn_0 up_1 dn_1 ... with sectors (N, Z, g) on every bond.
usage: export_so.py INSTANCE.json DMRGDIR TAG OUT.npz"""
import sys, json, numpy as np
sys.path.insert(0, '/home/claude/verifier')
from qrec_verify import chem
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
from pyblock2.algebra.io import MPSTools
f, out, tag, dst = sys.argv[1:5]
inst = json.load(open(f)); I = chem.integrals(inst); n = I['n_orb']; N = inst['n_sites']
sym = [1 if 'px' in l else 2 if 'py' in l else 0 for l in I['ao_labels']]
d = DMRGDriver(scratch=out+'/tmp', symm_type=SymmetryTypes.SU2, n_threads=1, stack_mem=2 << 30)
d.initialize_system(n_sites=n, n_elec=N, spin=0, orb_sym=sym)
ket = d.copy_mps(d.load_mps(tag=tag, nroots=1), tag='X'+tag)
if ket.dot != 1: ket = d.adjust_mps(ket, dot=1)[0]
z = d.mps_change_to_sz(ket, 'Z'+tag); P = MPSTools.from_block2(z)
q = lambda l: (int(l.n), int(l.twos), int(l.pg))
S = {(0, 0): 0, (1, 1): 1, (1, -1): 2, (2, 0): 3}
bonds = [{(0, 0, 0): 1}]; T = []                            # T[spin orbital][(occ, left sector)] = matrix
for i, t in enumerate(P.tensors):
    b = {}
    for x in t.blocks:
        a = np.asarray(x.reduced); lab = [q(l) for l in x.q_labels]
        if i == 0 and a.ndim == 2: lab, a = [(0, 0, 0)] + lab, a[None]
        elif i == n-1 and a.ndim == 2: a = a[..., None]
        b[S[lab[1][:2]], lab[0]] = a[:, 0, :]
    g = sym[i]; mids = sorted({(L[0]+(s & 1), L[1]+(s & 1), L[2] ^ (g*(s & 1))) for s, L in b}); A, B, bm = {}, {}, {}
    for M in mids:
        rows = [(0, M), (1, (M[0]-1, M[1]-1, M[2] ^ g))]; cols = [0, 1]
        dl = {u: next((b[k].shape[0] for k in ((u, L), (u+2, L)) if k in b), 0) for u, L in rows}
        dr = {c: next((b[k].shape[1] for k in ((2*c, rows[0][1]), (2*c+1, rows[1][1])) if k in b), 0) for c in cols}
        m = np.zeros((dl[0]+dl[1], dr[0]+dr[1]))
        for u, L in rows:
            for c in cols:
                if (u+2*c, L) in b: m[u*dl[0]:u*dl[0]+dl[u], c*dr[0]:c*dr[0]+dr[c]] = b[u+2*c, L]
        U, s, V = np.linalg.svd(m, full_matrices=False); k = max(1, int((s > 1e-15*max(s[0], 1e-300)).sum()))
        U, V = U[:, :k]*np.sqrt(s[:k]), np.sqrt(s[:k])[:, None]*V[:k]; bm[M] = k
        for u, L in rows:
            if dl[u]: A[u, L] = U[u*dl[0]:u*dl[0]+dl[u]]
        for c in cols:
            if dr[c]: B[c, M] = V[:, c*dr[0]:c*dr[0]+dr[c]]
    T += [A, B]; bonds.append(bm)
    bonds.append({(M[0]+c, M[1]-c, M[2] ^ (g*c)): a.shape[1] for (c, M), a in B.items()})
nz = lambda v: np.array(v, np.int32)
meta, data = [], []
for j, t in enumerate(T):
    for (o, L), a in sorted(t.items()): meta.append([j, o, *L, *a.shape]); data.append(a.ravel())
print('spin-orbital chain', len(T), 'blocks', len(meta), 'numbers', sum(map(len, data)), 'largest block', max(m[-1] for m in meta), 'largest bond', max(sum(b.values()) for b in bonds), 'most sectors', max(map(len, bonds)))
np.savez(dst, meta=nz(meta), data=np.concatenate(data), h=I['h'], eri=I['eri'], e0=I['e_nuc'], sym=nz(sym), n=n, N=N)
