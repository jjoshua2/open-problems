import numpy as np, itertools, sys
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
def build(L, bc):
    # state: two bitmasks (up, down)
    states=[]
    for up in range(1<<L):
        if bin(up).count('1')!=L//2: continue
        for dn in range(1<<L):
            if bin(dn).count('1')!=L//2: continue
            states.append((up,dn))
    idx={s:i for i,s in enumerate(states)}
    bonds=[(i,i+1) for i in range(L-1)]+([(L-1,0)] if bc=='P' else [])
    def D(s):
        return bin(s[0]&s[1]).count('1')
    Dv=np.array([D(s) for s in states])
    rows=[];cols=[];vals=[];pres=[]
    for n,(up,dn) in enumerate(states):
        for (i,j) in bonds:
            for spin in (0,1):
                occ=[up,dn][spin]
                for a,b in ((i,j),(j,i)):
                    if (occ>>a)&1 and not (occ>>b)&1:
                        new=occ ^ (1<<a) ^ (1<<b)
                        # fermion sign: count occupied between a and b in this spin string
                        lo,hi=min(a,b),max(a,b)
                        mask=((1<<hi)-1) ^ ((1<<(lo+1))-1)
                        sign=-1 if bin(occ&mask).count('1')%2 else 1
                        t=(new,dn) if spin==0 else (up,new)
                        m=idx[t]
                        rows.append(m);cols.append(n);vals.append(sign)
                        pres.append(Dv[m]==Dv[n])
    N=len(states)
    K=coo_matrix((vals,(rows,cols)),shape=(N,N)).tocsr()
    pres=np.array(pres)
    Kp=coo_matrix((np.array(vals)[pres],(np.array(rows)[pres],np.array(cols)[pres])),shape=(N,N)).tocsr()
    return states,Dv,K,Kp
if __name__=='__main__':
    L=int(sys.argv[1]); bc=sys.argv[2]
    states,Dv,K,Kp=build(L,bc)
    print(L,bc,'dim',len(states))
    for m in sorted(set(Dv)):
        sel=np.where(Dv==m)[0]
        if len(sel)==0: continue
        B=Kp[sel][:,sel]
        if B.nnz==0:
            print(' m',m,'dim',len(sel),'Kpres=0'); continue
        lo=eigsh(B.astype(float),k=1,which='SA',return_eigenvectors=False)[0]
        print(' m',m,'dim',len(sel),'min Kpres block',round(lo,6),'per defect',round(-lo/m,4) if m else None)
