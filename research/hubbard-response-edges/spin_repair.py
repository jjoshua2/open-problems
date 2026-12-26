"""Use spin competitors to repair a free filling with no tie."""
import numpy as np
from scipy import sparse
from itertools import combinations
from ferro import matrices,parts,low
from models import gutz
from controls import krylov,energy
from analyze import save

def raising(m,n):
    # Up sites first. Annihilate down at i, insert up at i.
    def basis(t):return list(combinations(range(12),t))
    u,d=basis(n),basis(6-n)
    a,b=[{p:i for i,p in enumerate(basis(t))} for t in [n+1,5-n]]
    rr=[];cc=[];sg=[]
    for i,p in enumerate(u):
        for j,q in enumerate(d):
            for l,h in enumerate(q):
                if h in p:continue
                dest=a[tuple(sorted(p+(h,)))]*len(b)+b[q[:l]+q[l+1:]]
                rr.append(dest);cc.append(i*len(d)+j)
                sg.append((-1)**(n+l+sum(x<h for x in p)))
    return sparse.csr_matrix((sg,(rr,cc)),shape=(len(a)*len(b),len(u)*len(d)),dtype=float)

def run():
    m,T,D,f=matrices()
    up=raising(m,3);up2=raising(m,4)
    x=np.arange(12)%4;y=np.arange(12)//4
    V=np.stack([np.ones(12,int),np.array([1,0,-1,0])[x],np.array([0,1,0,-1])[x],
        np.array([2,-1,-1])[y],np.array([0,1,-1])[y]],-1)
    spin2=np.repeat(np.linalg.det(V[np.array(list(combinations(range(12),5)))]),12)
    singlet,_=m.slater()
    trial=[singlet,up.T@(up2.T@spin2),f.astype(float)]
    for p,S in zip(trial,[0,2,3]):
        p/=np.linalg.norm(p)
        assert np.linalg.norm(up.T@(up@p)-S*(S+1)*p)<1.e-9
    labels={0:0,6:1,7:2}
    rows=[]
    for sid,sig,B,ids,M,W,d,z in parts(m,T,D,f):
        if sid not in labels:continue
        case=labels[sid]
        p=trial[case]
        assert np.linalg.norm(B@p[ids]-p)<1.e-8
        for U in [3,7,13]:
            H=m.H(U)
            q,g=gutz(H,D,p) if case!=2 else (p,0.)
            w,v=low(M,W,d,U)
            v=B@v[:,0]
            S2=v@(up.T@(up@v))
            y=krylov(H,q,6)
            res=dict(U=U,block=sig,trial_S=[0,2,3][case],g=g,block_energy=w[0],block_S2=S2,parent=q@(H@q))
            for k in [2,4,6]:res['K'+str(k)]=energy(H,y[:,:k+1])
            print(res,flush=True)
            rows.append(res)
    save('spin_repair.csv',rows)
if __name__=='__main__':run()

