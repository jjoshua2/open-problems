"""A constructive repair of E-131. Independent site-basis, double-precision check."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from models import Graph,Model,normalized,gutz
from controls import krylov,energy
from paths import path_vectors,project,subset,resolved
from fractions import Fraction as F
import csv,json
import numpy as np
def seeds(m):
    # Site ordering and exact real kinetic eigenspaces of the three-cycle.
    r=np.arange(9)
    x,y=r%3,r//3
    def minor(v):return v[m.occ[:,1]]-v[m.occ[:,0]]
    def modes(a):
        return minor(np.array([2,-1,-1])[a]),minor(np.array([0,1,-1])[a])
    X,S=modes(x);Y,R=modes(y)
    odd=np.outer(X,Y)-np.outer(Y,X)
    even=np.outer(X,X)+3*np.outer(S,S)-np.outer(Y,Y)-3*np.outer(R,R)
    a,b=normalized(even.ravel()),normalized(odd.ravel())
    for v in (a,b):assert np.linalg.norm(m.T@v+10*v)<1.e-12
    return a,b
def replay():
    m=Model(Graph(3,3,'PP',2))
    a,b=seeds(m)
    info=json.load(open('sector_certificate.json'))
    rows=[]
    for u in [2.,3.73,3.76,4.,8.,12.]:
        H=m.H(u)
        w=m.solve(u)[0]
        e0=w[0]
        if u==8:
            z=info['at_U8_total']['Z']
            assert abs(e0-float(F(z[0])))<1.e-11
        for label,p in [('constant_g2.25',normalized(np.exp(-2.25*m.d))),('even',a),('odd',b),
                        ('odd_optimized_g',gutz(H,m.d,b)[0])]:
            Q=krylov(H,p,36)
            B=path_vectors(m,p)
            epath,_=subset(resolved,list(B),*project(H,np.column_stack(list(B.values()))))
            for k in (0,1,2,4,8,9,12,16,24,32,36):
                v=Q[:,:k+1]
                # Zero roundoff leakage between exchange sectors.
                sign=-1 if label.startswith('odd') else 1
                mat=v.reshape(36,36,-1)
                sym=((mat+sign*mat.transpose(1,0,2))*.5).reshape(1296,-1)
                L,s,_=np.linalg.svd(sym,full_matrices=False)
                keep=L[:,s>1.e-9]
                val=energy(H,keep)
                rows.append(dict(U=u,seed=label,step=k,ritz=val,err_per_site=(val-e0)/9,
                                 hop2=epath,reference=e0))
                if ((u<=3.73 and label=='even' and k==9) or
                   (u>=3.76 and label=='odd' and k==36)):
                    assert abs(val-e0)<5e-10
                if u==8 and k in (2,8,24,36):
                    print(label,k,round(val,13),round((val-e0)/9,12),round(epath,12))
                if u==8 and label=='constant_g2.25' and k==36:
                    assert abs(val-float(F(info['at_U8_total']['A'][0])))<1e-10
    with open('sector_replay.csv','w') as f:
        wri=csv.DictWriter(f,fieldnames=rows[0].keys());wri.writeheader();wri.writerows(rows)
if __name__=='__main__':replay()
