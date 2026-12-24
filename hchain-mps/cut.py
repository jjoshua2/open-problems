"""Lower the bond dimension of a finished state, with sweeps at the new one. usage: cut.py INSTANCE OUTDIR TAG D
(from dmrg.py: SU(2) DMRG for an open hydrogen chain in the verifier's Loewdin orbitals, then the same MPS in SZ form.
usage: dmrg.py INSTANCE.json OUTDIR D1,D2,...   (saves after every bond dimension, resumes; the last one uses the accurate operator)"""
import sys, json, os, time, numpy as np
sys.path.insert(0, os.environ['QMBL_VERIFIER'])
from qrec_verify import chem
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
f, out, tag, D = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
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
# keep at least one state in every charge and spin sector the wavefunction can reach, however small its weight, so that
# the amplitude is not exactly zero on the rare configurations a random start visits
import inspect, textwrap, pyblock2.driver.core as C
src = textwrap.dedent(inspect.getsource(C.DMRGDriver.dmrg)); assert 'bw.b.TruncationTypes.RealDensityMatrix' in src
exec(compile(src.replace('bw.b.TruncationTypes.RealDensityMatrix', 'bw.b.TruncationTypes.KeepOne'), 'dmrg (KeepOne)', 'exec'), C.__dict__)
C.DMRGDriver.dmrg = C.__dict__.pop('dmrg')
mpo = build(1e-17)
ket = d.load_mps(tag=tag, nroots=1); ket = d.copy_mps(ket, tag='CUT')
if ket.dot != 2: ket = d.adjust_mps(ket, dot=2)[0]
t = time.time()
e = d.dmrg(mpo, ket, n_sweeps=6, bond_dims=[D]*6, noises=[0], thrds=[1e-9]*6, iprint=0, tol=1e-8, cutoff=0, real_density_matrix=True)
print(f"{inst['instance_id']} cut {tag} to D={D} E={e:.9f} E/N={e/N:.9f} {time.time()-t:.0f}s", flush=True)
d.copy_mps(ket, tag=f'E{D}')
