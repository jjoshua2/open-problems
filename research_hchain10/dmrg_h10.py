"""SU(2) x mirror DMRG (block2) for open 10-atom H chains in the verifier's Loewdin orbitals.
Adapted from research-index data/X-hchain-10-ccpvdz/dmrg3.py (Claude). Resumes per bond dimension.
usage: dmrg_h10.py INSTANCE.json OUTDIR D1,D2,... [sweeps per D]"""
import sys, json, os, time, resource, numpy as np
sys.path.insert(0, '/workspace/x_dense_3d_14_38/verifier1143')
from qrec_verify import chem
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
f, out, Ds = sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3].split(',')]
nsw = int(sys.argv[4]) if len(sys.argv) > 4 else 6
inst = json.load(open(f)); t0 = time.time(); I = chem.integrals(inst); n = I['n_orb']; N = inst['n_sites']
sym = [1 if 'px' in l else 2 if 'py' in l else 0 for l in I['ao_labels']]
h, g = I['h'].copy(), I['eri'].copy(); s = np.array(sym)
bad = (s[:, None] ^ s[None]) != 0; h[bad] = 0
p = s[:, None] ^ s[None]; b4 = (p[:, :, None, None] ^ p[None, None]) != 0; g[b4] = 0
print('n_orb', n, 'e_nuc', I['e_nuc'], flush=True)
os.makedirs(out, exist_ok=True)
d = DMRGDriver(scratch=out + '/tmp', symm_type=SymmetryTypes.SU2, n_threads=1, stack_mem=int(float(os.environ.get('STACK_GB', '0.8')) * (1 << 30)), min_mpo_mem=os.environ.get('MINMPO', '0') == '1')
d.initialize_system(n_sites=n, n_elec=N, spin=0, orb_sym=sym)
mpo = d.get_qc_mpo(h1e=h, g2e=g, ecore=I['e_nuc'], iprint=0)
print('mpo', f'{time.time()-t0:.0f}s', flush=True)
done = f'{out}/done.txt'; prev = [int(x) for x in open(done).read().split()] if os.path.exists(done) else []
if prev: ket = d.copy_mps(d.load_mps(tag=f'K{prev[-1]}'), tag='KET')
else: ket = d.get_random_mps(tag='KET', bond_dim=int(os.environ.get('D0', '40')), nroots=1, full_fci=False)
for D in [x for x in Ds if x not in prev]:
    t = time.time(); first = not prev and D == Ds[0]
    ns = [1e-3]*2 + [1e-4]*4 + [1e-5]*3 + [1e-6]*2 + [0] if first else [1e-5, 1e-6, 1e-7, 0]
    e = d.dmrg(mpo, ket, n_sweeps=12 if first else nsw, bond_dims=([D//3]*4 + [2*D//3]*3 + [D]*9 if first else [D]*20), noises=ns, thrds=[1e-6]*4 + [1e-8]*20 if first else [1e-8]*20, iprint=0, tol=1e-8)
    ds, dws, es = d.get_dmrg_results()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    line = f"RESULT {inst['instance_id']} D={D} E={e:.8f} E/N={e/N:.9f} dw={dws[-1]:.2e} {time.time()-t:.0f}s peakRSS_MB={rss:.0f}"
    print(line, flush=True); open(f'{out}/results.txt', 'a').write(line + '\n')
    d.copy_mps(ket, tag=f'K{D}'); prev.append(D); open(done, 'a').write(f'{D}\n')
