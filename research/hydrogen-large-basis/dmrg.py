"""DMRG (block2) of a hydrogen instance in a state's own orbitals, written as a qmbl-mps file.
usage: dmrg.py INSTANCE.json OUT.h5 D1,D2,... [m-groups] ; groups: e.g. s2x1y1 orbitals per atom and symmetry, or 'full'"""
import sys, json, os, time, numpy as np
sys.path.insert(0, 'verifier')
from qrec_verify import chem
from adapters.mps_numpy import write_mps
from pyblock2.driver.core import DMRGDriver, SymmetryTypes, MPOAlgorithmTypes
from adapters.mps_block2 import write_block2

def natural_orbitals(mol, log=print):
    from pyscf import scf, mp, lo
    mf = scf.RHF(mol).density_fit() if mol.nao > 160 else scf.RHF(mol)
    mf = scf.addons.remove_linear_dep_(mf, threshold=1e-6)
    mf.conv_tol = 1e-10; mf.kernel()
    pt = mp.MP2(mf); pt.kernel()
    dm = pt.make_rdm1(ao_repr=False)
    log('RHF', mf.e_tot, 'MP2', pt.e_tot, flush=True)
    return mf, dm

def frame(mol, groups, log=print):
    """groups {'s': a, 'x': b, 'y': b, ...}: natural orbitals per atom and mirror symmetry, each shell of N localised along z."""
    mf, dm = natural_orbitals(mol, log)
    C, N = mf.mo_coeff, mol.natm
    lab = [l.split()[2][2:] if len(l.split()) > 2 else '' for l in mol.ao_labels()]
    # mirror symmetries x -> -x, y -> -y of each atomic orbital from the overlap with reflected functions: use labels
    par = []
    for l in mol.ao_labels():
        t = l.split()[2].lstrip('0123456789')
        k, a = t[0], t[1:]
        odd = {'s': '', 'p': a, 'd': {'xy': 'xy', 'yz': 'y', 'xz': 'x'}.get(a, ''),
               'f': {'-3': 'y', '-2': 'xy', '-1': 'y', '1': 'x', '3': 'x'}.get(a.replace('+', ''), ''),
               'g': {'-4': 'xy', '-3': 'y', '-2': 'xy', '-1': 'y', '1': 'x', '3': 'x'}.get(a.replace('+', ''), ''),
               'h': {'-5': 'y', '-4': 'xy', '-3': 'y', '-2': 'xy', '-1': 'y', '1': 'x', '3': 'x', '5': 'x'}.get(a.replace('+', ''), '')}[k]
        par.append(('x' in odd) + 2 * ('y' in odd))
    par = np.array(par)
    S = mol.intor('int1e_ovlp'); z = mol.intor('int1e_r')[2]
    D = C @ dm @ C.T
    out, sym, pos, shell, occs = [], [], [], [], []
    for name, p in (('s', 0), ('x', 1), ('y', 2), ('d', 3)):
        k = groups.get(name, 0)
        if not k: continue
        ii = np.nonzero(par == p)[0]
        s = S[np.ix_(ii, ii)]
        w, U = np.linalg.eigh(s); ok = w > 1e-6
        X = U[:, ok] / np.sqrt(w[ok])
        o, V = np.linalg.eigh(X.T @ s @ D[np.ix_(ii, ii)] @ s @ X)
        X = X @ V[:, ::-1]; o = o[::-1]
        for a in range(k):
            Y = X[:, a * N:(a + 1) * N]
            zz, W = np.linalg.eigh(Y.T @ z[np.ix_(ii, ii)] @ Y)
            Q = np.zeros((mol.nao, N)); Q[ii] = Y @ W
            out.append(Q); sym += [p] * N; pos += zz.tolist(); shell += [a] * N
            occs += np.diag(W.T @ np.diag(o[a * N:(a + 1) * N]) @ W).tolist()
            log(name, a, 'occupations', o[a * N], o[(a + 1) * N - 1], flush=True)
        log(name, 'left out', o[k * N:].sum(), flush=True)
    F = np.concatenate(out, 1)
    order = np.lexsort((sym, shell, np.round(pos, 6)))
    return F[:, order], np.array(sym)[order], np.array(occs)[order]

if __name__ == '__main__':
    f, out, Ds = sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3].split(',')]
    grp = sys.argv[4] if len(sys.argv) > 4 else 'full'
    inst = json.load(open(f)); t0 = time.time(); mol = chem.molecule(inst); N = inst['n_sites']
    if grp == 'full':
        X = None; I = chem.integrals(inst)
        sym = [1 if 'px' in l else 2 if 'py' in l else 0 for l in I['ao_labels']]
    else:
        import re
        g = {a: int(b) for a, b in re.findall(r'([sxyd])(\d+)', grp)}
        X, sym, occ = frame(mol, g); inst2 = chem.attach_orbitals(inst, X); X = np.asarray(inst2[chem.FRAME_KEY]['C'])
        print('size of coefficients', np.linalg.norm(X, 2)); I = chem.integrals(inst2)
    n = I['n_orb']; print(n, 'orbitals', f'{time.time()-t0:.0f}s', flush=True)
    h, g = I['h'].copy(), I['eri'].copy(); s = np.array(sym)
    bad = (s[:, None] ^ s[None]) != 0; p = s[:, None] ^ s[None]; b4 = (p[:, :, None, None] ^ p[None, None]) != 0
    print('symmetry breaking', abs(h[bad]).max() if bad.any() else 0, abs(g[b4]).max() if b4.any() else 0, flush=True); h[bad] = 0; g[b4] = 0
    np.savez(out + '.ints.npz', h=h, eri=g, e0=I['e_nuc'], sym=s, n=n, N=N, **({} if X is None else {'orbitals': X}))
    d = DMRGDriver(scratch=out + '.tmp', symm_type=SymmetryTypes.SU2, n_threads=int(os.environ.get('NT', '4')), stack_mem=5 << 30)
    d.initialize_system(n_sites=n, n_elec=N, spin=0, orb_sym=list(map(int, s)))
    mpo = d.get_qc_mpo(h1e=h, g2e=g, ecore=I['e_nuc'], iprint=0, integral_cutoff=1e-10, algo_type=MPOAlgorithmTypes.Conventional); print('mpo', f'{time.time()-t0:.0f}s', flush=True)
    ket = d.get_random_mps(tag='KET', bond_dim=40, nroots=1, occs=np.maximum(occ, float(os.environ['FLOOR'])) if 'FLOOR' in os.environ else None)
    for j, D in enumerate(Ds):
        t = time.time(); first = j == 0
        e = d.dmrg(mpo, ket, n_sweeps=12 if first else 6, bond_dims=[D // 3] * 4 + [D] * 9 if first else [D] * 7,
                   noises=[1e-3] * 2 + [1e-4] * 3 + [1e-5] * 3 + [1e-6] * 2 + [0] if first else [1e-5, 1e-6, 0],
                   thrds=[1e-6] * 4 + [1e-8] * 9 if first else [1e-8] * 7, iprint=1, tol=1e-7)
        dw = d.get_dmrg_results()[1][-1]
        print(f'RESULT {inst["instance_id"]} m={n} D={D} E={e:.9f} E/N={e/N:.9f} dw={dw:.1e} {time.time()-t:.0f}s', flush=True)
        d.copy_mps(ket, tag=f'K{D}')
        ex = float(d.expectation(ket, mpo, ket, iprint=0) / d.expectation(ket, d.get_identity_mpo(), ket, iprint=0))
        write_block2(f'{out}.D{D}.h5', d, ket, orbitals=X, energy=ex, instance_id=inst['instance_id'])
        print('expectation of the written state', ex, flush=True)
        open(out + '.done', 'a').write(f'{D} {e:.10f}\n')
