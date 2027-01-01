import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from sectors import build

def ndd_op(states,L,bc):
    bonds=[(i,i+1) for i in range(L-1)]+([(L-1,0)] if bc=='P' else [])
    out=np.zeros(len(states))
    ends=np.zeros(len(states))
    for n,(up,dn) in enumerate(states):
        defect=[]
        for i in range(L):
            o=((up>>i)&1)+2*((dn>>i)&1)
            defect.append(o not in (1,2))
        out[n]=sum(1 for i,j in bonds if defect[i] and defect[j])
        ends[n]=defect[0]+defect[-1]
    return out,ends

for L,bc in [(6,'P'),(10,'P'),(8,'P'),(12,'P'),(6,'O'),(8,'O'),(10,'O'),(4,'O')]:
    states,Dv,K,Kp=build(L,bc)
    Ndd,ends=ndd_op(states,L,bc)
    worst=(1e9,None)
    for U in [0,0.5,1,2,3,4,5,6,8,10,16,20]:
        if U==0 and bc=='P' and L%4==0: continue
        H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
        e,v=eigsh(H,k=1,which='SA',tol=1e-9); v=v[:,0]; w=v*v
        D=float(np.dot(w,Dv)); nd=float(np.dot(w,Ndd)); en=float(np.dot(w,ends))
        r=nd/D
        if r<worst[0]: worst=(r,U,nd,D,en)
    print(bc,L,'min Ndd/D',round(worst[0],4),'U',worst[1],'Ndd',round(worst[2],4),'D',round(worst[3],4),'ends',round(worst[4],4),flush=True)
