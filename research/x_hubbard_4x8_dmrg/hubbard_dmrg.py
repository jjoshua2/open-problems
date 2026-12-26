"""SU(2) DMRG for a Hubbard lattice of the verifier. usage: dmrg.py INSTANCE_ID OUTDIR D1,D2,... [order: col|fold]
Saves after every bond dimension (K<D>) and after every sweep block; resumes. Energy per site printed."""
import sys, json, os, time, glob, numpy as np
sys.path.insert(0, '/workspace/x_dense_3d_14_38/verifier1143')
from qrec_verify import instance as I, hamiltonians as Hm
from qrec_verify.mps import hamiltonian_terms
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
iid, out, Ds = sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3].split(',')]; kind = sys.argv[4] if len(sys.argv) > 4 else 'col'
inst = json.load(open(f'/workspace/hubbard/qmbl/data/{iid}.json')); n = inst['n_sites']; os.makedirs(out, exist_ok=True)
basis, onsite, pairs = hamiltonian_terms(inst, None)
if __name__ == '__main__' and len(sys.argv) > 5 and sys.argv[5] == 'show': print(inst['params'], onsite[:3], pairs[:12]); sys.exit()
def order_of():
    if os.path.exists(f'{out}/order.npy'): return np.load(f'{out}/order.npy')
    a = [int(v) for v in iid.split('/')[1].split('_')[0].replace('rectangular-', '').split('x')] if 'x' in iid else [int(n**.5)]*2
    s, l = min(a), max(a)
    nb = {(min(i, j), max(i, j)) for i, j, *_ in pairs}
    idx = (lambda x, y: x*a[1]+y)                                          # checked below against the bonds
    short_first = a[0] <= a[1]
    f = {'col': list(range(s)), 'fold': [0] + [v for k in range(1, s//2+1) for v in ((k, s-k) if k != s-k else (k,))], 'snake': list(range(s))}[kind]
    o = [idx(p, q) if short_first else idx(q, p) for q in range(l) for p in (f if kind != 'snake' or q % 2 == 0 else f[::-1])]
    return np.array(o)
order = order_of(); np.save(f'{out}/order.npy', order); pos = np.argsort(order)
P = inst['params']; nel = P.get('N_up', P.get('Nf')) + P.get('N_dn', P.get('Nf'))
print(iid, inst['boundary'], 'electrons', nel, 'mean bond length', np.mean([abs(pos[i]-pos[j]) for i, j, *_ in pairs]), 'cut', max(sum(1 for i, j, *_ in pairs if min(pos[i], pos[j]) <= c < max(pos[i], pos[j])) for c in range(n)), flush=True)
d = DMRGDriver(scratch=out+'/tmp', symm_type=SymmetryTypes.SU2, n_threads=int(os.environ.get('NT', '4')), stack_mem=int(float(os.environ.get('MEM', '5'))*2**30))
d.initialize_system(n_sites=n, n_elec=nel, spin=0)
b = d.expr_builder()
for i, j, k, c in pairs:
    assert k == 'hop', k
    for p, q in ((pos[i], pos[j]), (pos[j], pos[i])): b.add_term('(C+D)0', [int(p), int(q)], 2**.5*c)
for i, name, c in onsite:
    assert name in ('nund', 'n_up_n_dn', 'docc', 'nn', 'ud'), name
    b.add_term('((C+(C+D)0)1+D)0', [int(pos[i])]*4, c)
mpo = d.get_mpo(b.finalize(), iprint=0)
done = sorted(int(os.path.basename(f)[1:-5]) for f in glob.glob(f'{out}/K*.done'))
if done:
    ket = d.load_mps(tag=f'K{done[-1]}', nroots=1); ket = d.copy_mps(ket, tag='KET')
    if ket.dot != 2: ket = d.adjust_mps(ket, dot=2)[0]
    Ds = [D for D in Ds if D > done[-1]]
else: ket = d.get_random_mps(tag='KET', bond_dim=Ds[0], nroots=1, occs=[nel/n]*n)
first = not done
for D in Ds:
    t = time.time(); m = (12, 6) if first else (3, 3)
    ns = ([1e-3]*4+[1e-4]*4+[1e-5]*4+[0]*6) if first else [1e-5, 1e-5, 1e-6, 0, 0, 0]
    e = d.dmrg(mpo, ket, n_sweeps=len(ns), bond_dims=[D]*len(ns), noises=ns, thrds=[1e-6]*(len(ns)-3)+[1e-8]*3, iprint=int(os.environ.get('IP', '0')), tol=1e-6)
    _, dw, es = d.get_dmrg_results(); first = False
    print(f'{iid} {kind} D={D} E={e:.8f} E/N={e/n:.9f} dw={dw[-1]:.2e} sweeps={len(es)} {time.time()-t:.0f}s', flush=True)
    d.copy_mps(ket, tag=f'K{D}'); open(f'{out}/K{D}.done', 'w').write(str(e))
