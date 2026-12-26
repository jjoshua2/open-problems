"""Post-hoc 3x3 diagnosis. Compare a deeper path with adding one kinetic shell."""
import numpy as np
from scipy.linalg import null_space,eigh
from itertools import combinations
from analyze import save
from blocks import graphs,U_LIST,sector,extend
from block_check import read

def extra(g,S):
    # Second distinct many-body kinetic energy at fixed Sz. Ties are indivisible.
    w,V=np.linalg.eigh(g.one_body())
    a,b=g.n+S,g.n-S
    A,B=[np.array(list(combinations(range(len(w)),n)),int) for n in (a,b)]
    E=w[A].sum(1)[:,None]+w[B].sum(1)[None,:]
    exc=E>E.min()+1.e-8
    if not exc.any():return np.empty((E.size,0)),np.inf
    en=E[exc].min()
    pairs=[(tuple(A[i]),tuple(B[j])) for i,j in zip(*np.where(abs(E-en)<1.e-8))]
    R={}
    for k,(p,q) in enumerate(pairs):
        for l,h in enumerate(q):
            if h in p:continue
            key=(tuple(sorted(p+(h,))),q[:l]+q[l+1:])
            R.setdefault(key,np.zeros(len(pairs)))[k]=(-1)**(a+l+sum(i<h for i in p))
    C=null_space(np.stack(list(R.values())),rcond=1.e-11) if R else np.eye(len(pairs))
    P=np.stack([np.outer(np.linalg.det(V[:,p][A]),np.linalg.det(V[:,q][B])).ravel() for p,q in pairs],1)
    return P@C,en-E.min()

def curves(g,S):
    T,d,P,free=sector(g,S)
    v,gap=extra(g,S)
    if v.shape[1]:assert np.linalg.norm(T@v-(free+gap)*v)<1.e-8
    starts=np.column_stack([P,v])
    assert np.linalg.norm(starts.T@starts-np.eye(starts.shape[1]))<1.e-8
    out={u:{} for u in U_LIST}
    for extra_start in (False,True):
        X=starts if extra_start else P
        H,D,k,Q=extend(T,d,X,3 if extra_start else 4)
        for name,depth in ([('wide2',2),('wide3',3)] if extra_start else [('old3',3),('deep4',4)]):
            mask=k<=depth
            for u in U_LIST:
                w,c=eigh(H[np.ix_(mask,mask)]+np.diag(u*D[mask]),subset_by_index=(0,0))
                state=Q[:,mask]@c[:,0]
                out[u][name]=(float(w[0]),int(mask.sum()),float(np.linalg.norm(T@state+(u*d-w[0])*state)),S)
        del Q
    return out

def run():
    refs={(r['graph'],int(r['U'])):r for r in read('block_errors.csv')}
    rows=[]
    for g in graphs():
        if g.x*g.y!=9:continue
        v=[curves(g,S) for S in range(g.n+1)]
        for u in U_LIST:
            r=refs[g.label(),u]
            row=dict(graph=g.label(),U=u)
            for k in ('old3','deep4','wide2','wide3'):
                e,_,res,s=min(t[u][k] for t in v)
                row[k]=(e-float(r['reference']))/9
                row[k+'_rank']=sum(t[u][k][1] for t in v)
                row[k+'_res']=res
                row[k+'_spin']=s
                assert row[k]>-1.e-8
            assert abs(row['old3']-float(r['all3']))<1.e-8
            assert row['wide3']<=min(row['old3'],row['wide2'])+1.e-8
            rows.append(row)
        print(g.label(),flush=True)
        save('next_shell.csv',rows)
if __name__=='__main__':run()
