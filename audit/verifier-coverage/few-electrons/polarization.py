import sys,json,glob; sys.path.insert(0,'path/to/verifier')
import numpy as np
from pyscf import gto,scf,dft
from qrec_verify import atoms as A, ecp as E, instance as I
# mean core polarization in a Hartree-Fock determinant: whole term, one-electron part, one-electron part plus nuclei-free pairs
for f in sorted(glob.glob('path/to/verifier/instances/*/*_ecepp.json')):
    d=json.load(open(f)); mol=A.molecule_of(d); base=json.load(open(f.replace('_ecepp','_eceppnocpp')))
    names=[A.SYMBOLS[int(z)-1] for z in mol.all_electron]
    ecp={f"{names[a]}{a}":[t["core"],[[-1 if l=="local" else int(l),[[[z,c] for p,z,c in terms if p==k-2] for k in range(7)]] for l,terms in t["channels"].items()]] for a,t in mol.potentials}
    pm=gto.M(atom=[(f"{s}{k}",tuple(a)) for k,(s,a) in enumerate(zip(names,mol.atoms))],unit='Bohr',basis='aug-cc-pvtz',ecp=ecp,spin=mol.n_up-mol.n_dn,verbose=0)
    mf=scf.UHF(pm).run(conv_tol=1e-9); g=dft.gen_grid.Grids(pm); g.level=5; g.build(); phi=pm.eval_gto('GTOval',g.coords)
    k,t=[(k,t) for k,t in mol.potentials][0]; al,w=t['polarization']; r=g.coords-mol.atoms[k]; s=np.maximum(np.linalg.norm(r,axis=1),1e-9); h=np.expm1(-(s/w)**2)**2/s**3
    ion=E.ion_field(mol,k); one=pair=0; T=np.zeros(3)
    for C,o in zip(mf.mo_coeff,mf.mo_occ):
        u=phi@C[:,o>0]; a=np.einsum('g,gx,gi,gj->xij',g.weights*h,r,u,u,optimize=True); T+=np.einsum('xii->x',a); pair-=np.sum(a*a); one+=np.sum(g.weights*(h*s)**2*(u*u).sum(1))
    full=-al/2*(one+pair+(T-ion)@(T-ion)); print(d['instance_id'].split('/')[1],'listed change',round(1e3*(d['rows'][0]['energy']-base['rows'][0]['energy']),2),'whole',round(1e3*full,2),'one-electron part',round(-1e3*al/2*one,2),flush=True)
