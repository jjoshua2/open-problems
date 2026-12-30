"""Independent checks on small systems. No target fit or parameter selection."""
from contextlib import redirect_stdout
import sys,io,runpy,itertools,json
import numpy as np
from pyscf import fci,ao2mo,scf,gto
from radial import translated
sys.argv=['pairs.py','4','1.4']
with redirect_stdout(io.StringIO()) as s:
    study=runpy.run_path('pairs.py')
out={'radial':{},'fci':{}}
x=study['x']
for row in map(json.loads,s.getvalue().splitlines()):
    basis=row['id'].split('_')[-1]
    mol,sc=study['molecule'](basis)
    raw=np.tile(sc,4)[:,None]*study['L']
    C=raw@study['invsqrt'](raw.T@mol.intor('int1e_ovlp')@raw)
    # Project explicitly into the full QZ/5Z basis, including all higher-l orbitals.
    full=gto.M(atom=mol.atom,basis=basis,unit='Bohr',verbose=0)
    cross=gto.intor_cross('int1e_ovlp',full,mol)@C
    D=np.linalg.solve(full.intor('int1e_ovlp'),cross)
    assert np.max(abs(D.T@cross-np.eye(4)))<1e-9
    # Contract in the full s shell span. Higher-l coefficients should vanish.
    idx=[i for i,label in enumerate(full.ao_labels()) if label.split()[2].endswith('s')]
    assert np.max(abs(np.delete(D,idx,axis=0)))<1e-7
    reduced=gto.M(atom=mol.atom,basis={'H':[a for a in gto.basis.load(basis,'H') if a[0]==0]},unit='Bohr',verbose=0)
    C=D[idx,:]
    h=C.T@scf.hf.get_hcore(reduced)@C
    g=ao2mo.incore.full(reduced.intor('int2e',aosym='s8'),C)
    ci=np.zeros((6,6))
    for a,b in itertools.product([0,1],repeat=2):
        k=fci.cistring.str2addr(4,2,(1<<a)+(1<<(b+2)))
        ci[k,k]=x[0,a]*x[1,b]
    E=(fci.direct_spin1.energy(h,g,ci,4,(2,2))+mol.energy_nuc())/4
    out['fci'][basis]=float(abs(E-row['E']))
for b in ['ccpvtz','ccpvqz','ccpv5z']:
    m,_=study['molecule'](b)
    out['radial'][b]=float(abs(translated(m)-m.intor('int2e',aosym='s8')).max())
assert max(out['fci'].values())<1e-9 and max(out['radial'].values())<1e-10
print(json.dumps(out,indent=2))
