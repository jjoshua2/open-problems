"""Frozen H10 CI, direct product and polar transport. No target SCF or eigensolve of H."""
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.linalg as la
from pyscf import ao2mo, fci, gto, scf

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'frozen-four'))
from radial import translated

ANCHORS = (1.55, 2.15, 2.65, 3.45)
MAIN = (1., 1.2, 1.4, 1.6, 1.8, 2., 2.4, 2.8, 3.2, 3.6)
NE = (5, 5)
TRIU = np.triu_indices(252)


def jobs():
    for n in (30, 50):
        for r in MAIN:
            for b in ('ccpvqz', 'ccpv5z'):
                yield n, r, b
    for n in (40, 60):
        for r in (2.25, 3.3):
            yield n, r, 'ccpvqz'


def polar(mat):
    u, s, vh = la.svd(mat, full_matrices=False)
    assert s.min() > 1.e-8, s
    return u @ vh, float(s.min())


# Same atomic space as ../frozen-four/large.py
def atom(b):
    return gto.M(atom='H 0 0 0',spin=1,basis={'H':[s for s in gto.basis.load(b,'H') if s[0]==0]},verbose=0)
def invsqrt(s):
    d,u=la.eigh(s)
    assert d.min()>1e-10,d.min()
    return (u/np.sqrt(d))@u.T
src=atom('ccpvtz')
A=la.eigh(scf.hf.get_hcore(src),src.intor('int1e_ovlp'))[1][:,:2]
def molecule(b, N, R, A=A):
    a=atom(b)
    S=a.intor('int1e_ovlp')
    B=la.solve(S,gto.intor_cross('int1e_ovlp',a,src)@A)
    norms=np.sqrt((B*(S@B)).sum(0)); B/=norms
    # Expand each of the two normalized radial contractions in normalized primitives.
    parts=[]
    for k in range(a.nbas):
        c=a.bas_ctr_coeff(k)@B[a.ao_loc_nr()[k]:a.ao_loc_nr()[k+1]]
        parts.extend([[float(x),*row.tolist()] for x,row in zip(a.bas_exp(k),c)])
    basis={'H':[[0,*parts]]}
    check=gto.M(atom='H 0 0 0',spin=1,basis=basis,verbose=0)
    assert abs(gto.intor_cross('int1e_ovlp',check,a)-B.T@S).max()<1e-10
    mol=gto.M(atom=[('H',(0,0,R*i)) for i in range(N)],basis=basis,unit='Bohr',verbose=0)
    return mol,norms


def path(r):
    return Path(f'h10-{r:g}.npz')


def read(r):
    with np.load(path(r), allow_pickle=False) as x:
        ci = np.zeros((252, 252))
        ci[TRIU] = x['upper']
        ci[(TRIU[1], TRIU[0])] = x['upper']
        assert abs(la.norm(ci) - 1) < 1.e-10
        return ci, x['active'], x['atomic'], float(x['total'])


def integrals(m, coeff, ao):
    h = coeff.T @ scf.hf.get_hcore(m) @ coeff
    v = ao2mo.restore(1, ao2mo.incore.full(ao, coeff), coeff.shape[1])
    return h, v


def source(r):
    assert r in ANCHORS
    m, _ = molecule('ccpvtz', 10, r)
    mf = scf.RHF(m)
    mf.conv_tol = 1.e-11
    mf.max_cycle = 120
    hf = mf.kernel()
    assert mf.converged
    S = mf.get_ovlp()
    occ, vir = np.split(mf.mo_coeff, [5], axis=1)
    # Keep precisely the five 1s combinations orthogonal to occupied orbitals.
    # Unconstrained top-five SVD lost a parity channel at r=1.55.
    complement = la.null_space(occ.T @ S[:, ::2])
    assert complement.shape == (10, 5)
    u, _ = polar(vir.T @ S[:, ::2] @ complement)
    v0 = vir @ u
    active = np.column_stack((occ, v0 @ la.eigh(v0.T @ mf.get_fock() @ v0)[1]))
    ao = m.intor('int2e', aosym='s8')
    err = np.max(abs(ao - translated(m)))
    assert err < 1.e-10
    h, v = integrals(m, active, ao)
    solver = fci.direct_spin0.FCI()
    solver.conv_tol = 1.e-12
    solver.max_cycle = 160
    E, ci = solver.kernel(h, v, 10, NE, ecore=m.energy_nuc())
    assert solver.converged and E < hf and np.max(abs(ci-ci.T)) < 1.e-10
    spin = solver.spin_square(ci, 10, NE)[0]
    assert abs(spin) < 1.e-8
    np.savez_compressed(path(r), active=active, upper=np.asarray(ci)[TRIU],
                        total=E, atomic=A, spacing=r)
    replay = predict(10, r, 'ccpvtz')
    assert abs(replay['direct'] - E/10) < 1.e-9
    return dict(r=r, hf=hf/10, fci=E/10, spin2=spin, eri_error=err,
                replay=replay, sha256=hashlib.sha256(path(r).read_bytes()).hexdigest())


def sine(n):
    i = np.arange(1, n+1)
    return np.sqrt(2/(n+1)) * np.sin(np.pi/(n+1) * np.outer(i, i))


def setup(n, r, b):
    assert n % 10 == 0
    donor = min(ANCHORS, key=lambda x: (round(abs(x-r), 8), x))
    ci, active, atomic, E = read(donor)
    m, norms = molecule(b, n, r, atomic)
    s = m.intor('int1e_ovlp')
    raw = np.tile(norms, n)[:, None] * np.kron(np.eye(n//10), active)
    D = raw @ invsqrt(raw.T @ s @ raw)
    site, site_min = polar(D.T @ s[:, ::2])
    f = site @ sine(n)[:, :n//2]
    P = f @ f.T
    U = np.zeros((n, n))
    occ = np.arange(n) % 10 < 5
    U[:, occ], omin = polar(P[:, occ])
    U[:, ~occ], vmin = polar((np.eye(n) - P)[:, ~occ])
    err = max(abs(D.T@s@D - np.eye(n)).max(), abs(U.T@U - np.eye(n)).max(),
              abs(U[:, occ]@U[:, occ].T-P).max())
    assert err < 1.e-8
    info = dict(instance=f'Hchain/chain_{n}_O_R{r:g}_{b}', donor=donor,
                ortho=err, smin=min(omin, vmin), site_min=site_min)
    return m, D, U, ci, info


def product(h, v, enuc, d, g):
    """Exact spin-summed product expectation using each tile's connected 2-RDM."""
    n = len(h)
    P = np.kron(np.eye(n//10), d)
    J = np.einsum('pqrs,rs->pq', v, P)
    K = np.einsum('pqrs,qr->ps', v, P)
    e = enuc + ((h + .5*J - .25*K)*P).sum()
    if g is not None:
        cumulant = g - np.einsum('pq,rs->pqrs', d, d) + .5*np.einsum('ps,qr->pqrs', d, d)
        for i in range(0, n, 10):
            sl = slice(i, i+10)
            e += .5 * np.sum(cumulant * v[sl, sl, sl, sl])
    return e/n


def predict(n, r, b):
    m, D, U, ci, info = setup(n, r, b)
    d, g = fci.direct_spin1.make_rdm12(ci, 10, NE)
    assert abs(d.trace()-10) < 1.e-9 and abs(np.einsum('pprr', g)-90) < 1.e-8
    h, v = integrals(m, D, translated(m))
    enuc = m.energy_nuc()
    direct = product(h, v, enuc, d, g)
    h = U.T @ h @ U
    v = np.einsum('pqrs,pi,qj,rk,sl->ijkl', v, U, U, U, U, optimize=True)
    aligned = product(h, v, enuc, d, g)
    det = product(h, v, enuc, np.diag([2.]*5 + [0.]*5), None)
    return dict(**info, direct=direct, aligned=aligned, det=det)


if __name__ == '__main__':
    start = time.process_time()
    if sys.argv[1] == 'list':
        for j in jobs():
            print(*j)
        sys.exit()
    if sys.argv[1] == 'source':
        result = source(float(sys.argv[2]))
    else:
        j = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
        assert j in jobs()
        result = predict(*j)
    print(json.dumps(dict(**result, cpu=time.process_time()-start), allow_nan=False))
