"""Rebuild only the source. Score in the original uncompressed s functions
by direct Coulomb/exchange rather than transforming the ERI tensor.
"""
import sys, numpy as np, json, time
if int(sys.argv[1]) != 30:
    print("Direct JK spot checks are scoped to H30. See frozen.py for H50.",file=sys.stderr)
    sys.exit(0)
from pyscf import scf, gto
from pathlib import Path
src_code=Path('pairs.py').read_text().split("for b in ['ccpvqz'")[0]
exec(compile(src_code,'pairs.py','exec'))
target={d['id']:d for d in map(json.loads,open("predictions.jsonl"))}
for basis in ['ccpvqz','ccpv5z']:
    ref=target[f'Hchain/chain_{N}_O_R{R:g}_{basis}']
    t=atom(basis)
    # Build the map directly in the full radial span, without re-contracting.
    B=la.solve(t.intor('int1e_ovlp'),gto.intor_cross('int1e_ovlp',t,src)@A)
    tchain=gto.M(atom=m.atom,unit='Bohr',basis={'H':t._basis['H']},verbose=0)
    raw=np.kron(np.eye(N),B)@L
    S=tchain.intor('int1e_ovlp')
    D=raw@la.inv(la.sqrtm(raw.T@S@raw))
    assert abs(D.T@S@D-np.eye(N)).max()<1e-8
    # Full orbitals omit p,d,... by assigning zero coefficients, a subspace.
    dm=np.einsum('ai,bi->iab',D,D)
    J,K=scf.hf.get_jk(tchain,dm,hermi=1)
    j=np.einsum('iab,jab->ij',J,dm,optimize=True)
    k=np.einsum('iab,jab->ij',K,dm,optimize=True)
    h=np.einsum('iab,ab->i',dm,scf.hf.get_hcore(tchain))
    c=x.ravel()
    p=c*c
    # Begin with fractional occupations. Remove all within-pair terms,
    # then restore exactly one pair and its off-diagonal interaction.
    W=2*j-k
    E=tchain.energy_nuc()+2*h@p+p@W@p
    for i in range(0,N,2):
        sl=slice(i,i+2)
        E-=p[sl]@W[sl,sl]@p[sl]
        E+=c[sl]@k[sl,sl]@c[sl]
    delta=float(E/N-ref['E'])
    print(json.dumps(dict(id=ref['id'],energy=float(E/N),delta=delta,seconds=time.time()-start)),flush=True)
    assert abs(delta)<1e-8
