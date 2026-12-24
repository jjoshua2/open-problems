"""SU(2) DMRG for an open hydrogen chain in the verifier's Loewdin orbitals, then the same MPS in SZ form.
usage: dmrg.py INSTANCE.json OUTDIR D1,D2,...   (saves after every bond dimension, resumes; the last one uses the accurate operator)"""
import sys, json, os, time, numpy as np
sys.path.insert(0, os.environ['QMBL_VERIFIER'])
from qrec_verify import chem
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
f, out, Ds = sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3].split(',')]
inst = json.load(open(f)); I = chem.integrals(inst); n = I['n_orb']; N = inst['n_sites']
os.makedirs(out, exist_ok=True)
d = DMRGDriver(scratch=out+'/tmp', symm_type=SymmetryTypes.SU2, n_threads=int(os.environ.get('NT', '4')), stack_mem=4<<30)
d.initialize_system(n_sites=n, n_elec=N, spin=0)
from pyblock2.driver.core import MPOAlgorithmTypes
t0 = time.time()
def build(cut):                                            # loose operator while the state forms, tight for the last pass
    t0 = time.time()
    m = d.get_qc_mpo(h1e=I['h'], g2e=I['eri'], ecore=I['e_nuc'], iprint=0, integral_cutoff=min(1e-11, cut*1e4), cutoff=cut,
                     algo_type=MPOAlgorithmTypes.FastBlockedDisjointSVD)
    print(f'operator, cutoff {cut}, {time.time()-t0:.0f}s', flush=True); return m
mpo = None
import glob
done = [D for D in Ds if glob.glob(f'{out}/K{D}.done')]
if done:
    ket = d.load_mps(tag=f'K{done[-1]}', nroots=1); ket = d.copy_mps(ket, tag='KET')
    if ket.dot != 2: ket = d.adjust_mps(ket, dot=2)[0]
    Ds = [D for D in Ds if D > done[-1]]
else: ket = d.get_random_mps(tag='KET', bond_dim=Ds[0], nroots=1, occs=[1.0]*n)
FIRST = Ds[0] if not done else None; LAST = int(sys.argv[3].split(',')[-1])
for D in Ds:
    t = time.time()
    first = D == FIRST
    tight = D == LAST
    if mpo is None or tight: mpo = build(1e-17 if tight else 1e-9)
    t = time.time()
    e = d.dmrg(mpo, ket, n_sweeps=40 if first else 8, bond_dims=[D//2]*12+[D]*50 if first else [D]*50,
               noises=([1e-4]*14+[1e-5]*8+[1e-6]*4+[0]) if first else [1e-6, 1e-7, 0],
               thrds=[1e-6]*22+[1e-8]*4+[1e-9]*50 if first else [1e-9]*20, iprint=int(os.environ.get('IP','0')), tol=1e-7 if tight else 1e-6)
    ds, dws, es = d.get_dmrg_results()
    print(f"{inst['instance_id']} D={D} E={e:.9f} E/N={e/N:.9f} dw={dws[-1]:.2e} {time.time()-t:.0f}s", flush=True)
    d.copy_mps(ket, tag=f'K{D}'); open(f'{out}/K{D}.done','w').write(str(e))
