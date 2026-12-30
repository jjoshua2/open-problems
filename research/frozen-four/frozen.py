"""Replay just the 12 hydrogen improvements with saved sources. No SCF or fitting."""
from pathlib import Path
import sys, json, time
import numpy as np
from pyscf import gto,ao2mo,scf
from scipy import linalg as la
from radial import pack
def replay(N,R,states,refs):
    tag=f'{N}_{R}_'
    x,L=states[tag+'x'],states[tag+'L']
    assert abs((x*x).sum(axis=1)-1).max()<1e-10
    def radial(b):return {'H':[s for s in gto.basis.load(b,'H') if s[0]==0]}
    def atom(b):return gto.M(atom="H 0 0 0",basis=radial(b),spin=1,verbose=0)
    s=atom("ccpvtz")
    A=la.eigh(scf.hf.get_hcore(s),s.intor("int1e_ovlp"))[1][:,:2]
    for b in ('ccpvqz','ccpv5z'):
        start=time.time()
        ref=refs[f'Hchain/chain_{N}_O_R{R:g}_{b}']
        t=atom(b)
        B=la.solve(t.intor('int1e_ovlp'),gto.intor_cross('int1e_ovlp',t,s)@A)
        m=gto.M(atom=[('H',(0,0,i*R)) for i in range(N)],basis=radial(b),unit='Bohr',verbose=0)
        W=np.kron(np.eye(N),B)
        raw=W@L
        D=L@la.inv(la.sqrtm(raw.T@m.intor('int1e_ovlp')@raw))
        h=D.T@W.T@scf.hf.get_hcore(m)@W@D
        # Full radial target integrals, shell 0 fixed by translation.
        p=t.nao_nr()
        assert t.nbas==p and m.nao_nr()==p*N
        tab=m.intor("int2e",aosym="s1",shls_slice=(0,p,0,p*N,0,p*N,0,p*N))
        a=B.T@tab.reshape(p,-1)
        del tab
        for _ in range(3):
            a=(a.reshape(-1,p)@B).reshape(2,-1,N,2)
            a=a.transpose(0,2,3,1)
        # Last orbital was moved to front three times. Reorder (j,k,l).
        a=a.reshape(2,2*N,2*N,2*N)
        i,j=np.tril_indices(2*N)
        eri=pack(a[:,:,i,j],N)
        v=ao2mo.restore(1,ao2mo.incore.full(eri,D),N)
        J=np.einsum('iijj->ij',v)
        K=np.einsum('ijji->ij',v)
        c=x.ravel(); w=c*c
        V=2*J-K
        E=m.energy_nuc()+2*h.diagonal()@w+w@V@w
        for i in range(0,N,2):
            sl=slice(i,i+2)
            E+=c[sl]@K[sl,sl]@c[sl]-w[sl]@V[sl,sl]@w[sl]
        err=float(E/N-ref['E'])
        print(json.dumps(dict(id=ref['id'],energy=float(E/N),delta=err,seconds=time.time()-start)),flush=True)
        assert abs(err)<1e-8
if __name__=='__main__':
    refs={r['id']:r for r in map(json.loads,open('predictions.jsonl'))}
    with np.load('sources.npz',allow_pickle=False) as data:
        for n in (30,50):
            for r in (2,2.4,2.8):replay(n,r,data,refs)
