"""DMRG states for a family of hydrogen rows (same number of atoms and orbital shells), each started from the last one.
usage: family.py OUTDIR GROUPS FIRST_D,..,D NEXT_D INSTANCE.json ...
GROUPS e.g. s3x1y1: natural-orbital shells per atom and mirror symmetry; s70: the 70 most occupied orbitals in all.
First row: all of FIRST_D from scratch; the others start from the state before, at NEXT_D. Every state is written as
OUTDIR/<row>.h5 and finished rows are skipped. Environment:
  VERIFIER  folder of the patched verifier
  FLOOR     starting occupations at least this (0.05 for long chains; leave out for 10 atoms)
  SCREEN    integrals below this are left out of the search, which needs memory for each one (1e-5 at 50 atoms).
            The file then states no energy. The score always uses every integral.
  FIT=1     density-fitted integrals for the search (much faster at 700 functions); the score uses exact ones
  RESUME=1  a new process goes on from the last state of the same OUTDIR and GROUPS. One process per row needs less
            memory: at 50 atoms in cc-pVTZ a single process was killed at its second row (16 GB)
  STACK, MEM  memory in GB for block2 and in MB for the orbitals"""
import sys, json, os, re, subprocess, time, shutil, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get('VERIFIER', '/home/user/qvx'))
from qrec_verify import chem
from adapters.mps_block2 import write_block2
from pyblock2.driver.core import DMRGDriver, SymmetryTypes

SCREEN = float(os.environ.get('SCREEN', '1e-12'))

FIT = int(os.environ.get('FIT', '0'))
MEM = int(os.environ.get('MEM', '10000'))

def say(*a): print(*a, flush=True)

def parities(mol):
    """1: odd under x -> -x, 2: odd under y -> -y (sum of both) for every atomic orbital."""
    M = {'f': {-3: 2, -2: 3, -1: 2, 0: 0, 1: 1, 2: 0, 3: 1}}
    out = []
    for l in mol.ao_labels():
        t = l.split()[2].lstrip('0123456789'); k, a = t[0], t[1:]
        if k == 's': p = 0
        elif k == 'p': p = {'x': 1, 'y': 2, 'z': 0}[a]
        elif k == 'd': p = {'xy': 3, 'yz': 2, 'xz': 1}.get(a, 0)
        else:
            m = int(a.replace('+', ''))                       # real harmonics: m > 0 cos(m phi), m < 0 sin(|m| phi)
            p = (1 if m > 0 else 2) if abs(m) % 2 else (0 if m >= 0 else 3)
        out.append(p)
    return np.array(out)

def density(mol, R):
    """Spin-summed MP2 density matrix in atomic orbitals; from unrestricted Hartree-Fock (Neel start) at long bonds."""
    from pyscf import scf
    from pyscf.mp.dfmp2_native import DFMP2
    from pyscf.mp.dfump2_native import DFUMP2
    aux = {'cc-pvdz': 'cc-pvdz-ri', 'cc-pvtz': 'cc-pvtz-ri', 'cc-pvqz': 'cc-pvqz-ri', 'cc-pv5z': 'cc-pv5z-ri',
           'aug-cc-pvtz': 'aug-cc-pvtz-ri', 'aug-cc-pvqz': 'aug-cc-pvqz-ri'}[mol.basis.lower()]
    def mp2(cls, mf):
        for x in (aux, 'cc-pvtz-ri', 'cc-pvdz-ri'):              # a nearly dependent auxiliary set fails: take a smaller one
            try:
                pt = cls(mf, auxbasis=x); pt.kernel(); return pt
            except np.linalg.LinAlgError: say('auxiliary set', x, 'is nearly dependent')
        raise np.linalg.LinAlgError('no auxiliary set works')
    def go(mf):
        mf = scf.addons.remove_linear_dep_(mf.density_fit(), threshold=1e-6); mf.conv_tol = 1e-9; mf.max_cycle = 100; mf.max_memory = MEM - 1000
        return mf
    if R < 1.9:
        mf = go(scf.RHF(mol)); mf.kernel(); pt = mp2(DFMP2, mf); D = pt.make_rdm1_unrelaxed(ao_repr=False); C = mf.mo_coeff
        say('RHF', mf.e_tot, mf.converged, 'MP2', pt.e_tot); return C @ D @ C.T
    mf = go(scf.UHF(mol)); a, b = mf.get_init_guess(); lab = [int(l.split()[0]) % 2 for l in mol.ao_labels()]; s = np.array(lab)
    d = a + b; f = np.where(s[:, None] == s[None], 0.5, 0.5); a = d * f; b = d * f
    for x, k in ((a, 1.6), (b, .4)): x[np.ix_(s == 0, s == 0)] *= k; x[np.ix_(s == 1, s == 1)] *= 2 - k
    mf.kernel(np.array([a, b])); pt = mp2(DFUMP2, mf); D = pt.make_rdm1_unrelaxed(ao_repr=False)
    say('UHF', mf.e_tot, mf.converged, 'S^2', mf.spin_square()[0], 'MP2', pt.e_tot)
    return sum(c @ x @ c.T for c, x in zip(mf.mo_coeff, D))

def frame(mol, groups, R):
    N = mol.natm; par = parities(mol); S = mol.intor('int1e_ovlp'); z = mol.intor('int1e_r')[2]; D = density(mol, R)
    home = np.array([int(l.split()[0]) for l in mol.ao_labels()]); P = S @ D @ S
    cols, key, occs = [], [], []
    for name, p in (('s', 0), ('x', 1), ('y', 2), ('d', 3)):
        k = groups.get(name, 0)
        if not k: continue
        ii = np.nonzero(par == p)[0]; w, U = np.linalg.eigh(S[np.ix_(ii, ii)]); ok = w > 1e-5; X = U[:, ok] / np.sqrt(w[ok])
        o, V = np.linalg.eigh(X.T @ P[np.ix_(ii, ii)] @ X); X, o = (X @ V)[:, ::-1], o[::-1]
        low = np.zeros((mol.nao, mol.nao)); 
        w2, U2 = np.linalg.eigh(S[np.ix_(ii, ii)]); half = (U2 * np.sqrt(np.maximum(w2, 0))) @ U2.T
        extra = 0
        if k > 9: k, extra = divmod(k, N)                       # e.g. s70 for 50 atoms: one shell and the 20 next orbitals
        for a in range(k):
            Y = X[:, a * N:(a + 1) * N]; _, W = np.linalg.eigh(Y.T @ z[np.ix_(ii, ii)] @ Y); Q = Y @ W; L = half @ Q
            v = np.array([L[home[ii] == i, i] for i in range(N)]); m = v[N // 2 - 1].copy(); m *= np.sign(m[np.argmax(abs(m))])
            for i in list(range(N // 2 - 1, -1, -1)): m2 = v[i]; g = 1 if m2 @ m >= 0 else -1; Q[:, i] *= g
            for i in range(N // 2, N): g = 1 if v[i] @ m >= 0 else -1; Q[:, i] *= g
            F = np.zeros((mol.nao, N)); F[ii] = Q; cols.append(F); key += [(i, a, p) for i in range(N)]
            occs += np.einsum('ij,jk,ki->i', Q.T, P[np.ix_(ii, ii)], Q).tolist()
        if extra:
            Y = X[:, k * N:k * N + extra]; pos, W = np.linalg.eigh(Y.T @ z[np.ix_(ii, ii)] @ Y); Q = Y @ W
            Q *= np.sign([q[np.argmax(abs(q))] for q in (half @ Q).T]); F = np.zeros((mol.nao, extra)); F[ii] = Q; cols.append(F)
            at = np.sort(mol.atom_coords()[:, 2]); key += [(float(np.interp(x, at, np.arange(N))), k, p) for x in pos]
            occs += np.einsum('ij,jk,ki->i', Q.T, P[np.ix_(ii, ii)], Q).tolist()
        say(name, 'shell ends', [f'{o[a * N]:.1e}..{o[(a + 1) * N - 1]:.1e}' for a in range(k)], 'left out', f'{o[k * N:].sum():.2e}')
    order = sorted(range(len(key)), key=lambda i: key[i])
    return np.concatenate(cols, 1)[:, order], np.array([key[i][2] for i in order]), np.array(occs)[order]

def orbitals(f, grp, path):
    """Orbitals and integrals of one row, in a process of its own: pyscf and block2 each need most of the memory."""
    import pyscf
    pyscf.lib.param.MAX_MEMORY = MEM
    inst = json.load(open(f)); mol = chem.molecule(inst); mol.max_memory = MEM
    X, sym, occ = frame(mol, {a: int(b) for a, b in re.findall(r'([sxyd])(\d+)', grp)}, float(inst['params']['R']))
    i2 = chem.attach_orbitals(inst, X); C = np.asarray(i2[chem.FRAME_KEY]['C']); C = C.reshape(mol.nao, -1); say('orbitals ready')
    if FIT:
        from pyscf import ao2mo, df
        fit = df.DF(mol); fit.max_memory = MEM; m = C.shape[1]
        I = dict(h=C.T @ (mol.intor('int1e_kin') + mol.intor('int1e_nuc')) @ C, eri=ao2mo.restore(1, fit.ao2mo(C), m), e_nuc=mol.energy_nuc())
    else: I = chem.integrals(i2)
    np.savez(path, X=np.asarray(i2[chem.FRAME_KEY]['C']), sym=sym, occ=occ, h=I['h'], eri=I['eri'], e_nuc=I['e_nuc'])

if __name__ == '__main__' and sys.argv[1] == '--orbitals':
    orbitals(*sys.argv[2:])
elif __name__ == '__main__':
    out, grp, first, nxt, files = sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3].split(',')], int(sys.argv[4]), sys.argv[5:]
    os.makedirs(out, exist_ok=True); groups = {a: int(b) for a, b in re.findall(r'([sxyd])(\d+)', grp)}
    tmp = f'{os.path.abspath(out)}-tmp-{grp}'; d = ket = mpo = None
    for f in files:
        inst = json.load(open(f)); row = os.path.basename(f)[:-5]; path = f'{out}/{row}.h5'
        if os.path.exists(path): continue
        t0 = time.time(); N = inst['n_sites']; say('ROW', row); z = f'{tmp}-{row}.npz'
        if not os.path.exists(z) and subprocess.run([sys.executable, __file__, '--orbitals', f, grp, z]).returncode:
            say('SKIP', row); continue
        I = dict(np.load(z)); X, sym, occ = I['X'], I['sym'], I['occ']; say(f'orbitals and integrals {time.time()-t0:.0f}s, size {np.linalg.norm(X, 2):.1f}')
        h, g, n = I['h'], I['eri'], len(sym); s = sym[:, None] ^ sym[None]; h[s != 0] = 0; g[(s[:, :, None, None] ^ s[None, None]) != 0] = 0
        mpo = None
        if d is None:
            more = os.environ.get('RESUME') == '1' and os.path.exists(f'{tmp}/KET-mps_info.bin')
            if not more: shutil.rmtree(tmp, ignore_errors=True)
            d = DMRGDriver(scratch=tmp, symm_type=SymmetryTypes.SU2, n_threads=4, stack_mem=int(float(os.environ.get('STACK', '4')) * 2**30))
            d.initialize_system(n_sites=n, n_elec=N, spin=0, orb_sym=[int(x) for x in sym])
        g[abs(g) < SCREEN] = 0; say(f'integrals kept {np.count_nonzero(g) / g.size:.3f}'); fd = d.write_fcidump(h, g, ecore=float(I['e_nuc'])); mpo = d.get_conventional_qc_mpo(fd, iprint=0)
        del g, I; say(f'mpo {time.time()-t0:.0f}s')
        if ket is None and more: ket = d.load_mps('KET', nroots=1); say('goes on from the state in', tmp)
        fresh = ket is None
        if fresh:
            fl = os.environ.get('FLOOR'); ket = d.get_random_mps(tag='KET', bond_dim=40, nroots=1, occs=None if fl is None else np.maximum(occ, float(fl)))
        for j, D in enumerate(first if fresh else [nxt]):
            t = time.time(); cold = fresh and j == 0
            e = d.dmrg(mpo, ket, n_sweeps=14 if cold else 6, bond_dims=[max(D // 3, 30)] * 4 + [D] * 10 if cold else [D] * 6,
                       noises=[1e-3] * 2 + [1e-4] * 3 + [1e-5] * 3 + [1e-6] * 2 + [0] if cold else [1e-5, 1e-5, 1e-6, 0],
                       thrds=[1e-6] * 4 + [1e-7] * 10 if cold else [1e-6, 1e-7, 1e-7, 1e-8, 1e-8, 1e-8], iprint=0, tol=1e-6 * N)
            say(f'  D={D} E/N={e/N:.7f} dw={d.get_dmrg_results()[1][-1]:.1e} {time.time()-t:.0f}s')
        ex = e if SCREEN > 1e-9 else float(d.expectation(ket, mpo, ket, iprint=0) / d.expectation(ket, d.get_identity_mpo(), ket, iprint=0))
        write_block2(path + '.part', d, ket, orbitals=X, energy=None if SCREEN > 1e-9 else ex, instance_id=inst['instance_id']); os.rename(path + '.part', path)
        os.remove(z)
        v = [r['energy'] / N for r in inst['rows'] if r.get('bound_type') == 'variational']
        say(f'DONE {row} E/N={ex/N:.7f} listed {min(v):.6f} m={n} D={D} total {time.time()-t0:.0f}s {os.path.getsize(path)/1e6:.0f}MB')
