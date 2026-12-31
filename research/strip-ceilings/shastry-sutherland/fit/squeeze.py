"""fewer channels for the field of the seam: at every bond the operators to the left and right are weighted with the state, and only the combinations that act on it are kept"""
import numpy as np, math
from mfloop import setfield
class Op:
    def __init__(S,st,T): S.W=len(T); S.st=st; S.T=T; S.count=[{r:len(v) for r,v in s.items()} for s in st]
def squeeze(S,F,tol,say=print):
    """S: strip state that already lives in the field F"""
    W=S.W; S.left(); S.right(); S.left(); S.right(); Lb=[None]*W; L=S.L
    for y in range(W): L=S.advL(y,L,S.AL[y]); Lb[y]=L
    i=F.st[-1][0]['S']; N1=[]; N2=[]; st=[]
    for y in range(W):
        C={k:c.astype(np.float64) for k,c in S.C[y].items()}; n=math.sqrt(sum(float(np.vdot(c,c)) for c in C.values())); C={k:c/n for k,c in C.items()}; L,R=Lb[y],S.Rs[y]; M1={}; M2={}; s_={}
        svs={}
        for r,names in F.st[y].items():
            if r not in L or r not in R: continue
            m=len(names); iS,iE=(names['S'],names['E']) if r==0 else (None,None); A=[]; B=[]; l=np.zeros(m); q=np.zeros(m)
            for (a,b),x in L[r].items():
                if (a,b) not in R[r]: continue
                x=x.astype(np.float64); z=R[r][a,b].astype(np.float64)
                if r==0 and a==b: l+=np.einsum('ab,acn,cb->n',C[a],x,C[a],optimize=True); q+=np.einsum('ab,cbn,ac->n',C[a],z,C[a],optimize=True)
            for (a,b),x in L[r].items():
                if (a,b) not in R[r]: continue
                x=x.astype(np.float64); z=R[r][a,b].astype(np.float64)
                if r==0 and a==b: x=x-np.eye(len(x))[:,:,None]*l; z=z-np.eye(len(z))[:,:,None]*q
                A.append(np.einsum('abn,bc->acn',x,C[b],optimize=True).reshape(-1,m)); B.append(np.einsum('cb,abn->can',C[b],z,optimize=True).reshape(-1,m))      # L acts on the left index of C, R on the right one
            A=np.concatenate(A); B=np.concatenate(B); keep=np.array([j for j in range(m) if j not in (iS,iE)],int); A,B=A[:,keep],B[:,keep]; GA,GB=A.T@A,B.T@B
            root=lambda G: (lambda e,u: u*np.sqrt(np.clip(e,0,None)))(*np.linalg.eigh(G)); R1,R2=root(GA),root(GB); u,s,v=np.linalg.svd(R1.T@R2); svs[r]=(names,keep,l,q,R1,R2,u,s,v.T,iS,iE)
        for r,(names,keep,l,q,R1,R2,u,s,v,iS,iE) in svs.items():
            k=int((s>tol).sum()); m=len(names); X=R2@v[:,:k]/np.sqrt(s[:k]); Y=R1@u[:,:k]/np.sqrt(s[:k])      # L_new = L X, R_new = R Y
            if r==0:
                a=np.zeros((m,k+2)); b=np.zeros((k+2,m)); a[iS,0]=1; a[iE,k+1]=1; b[0,iS]=1; b[k+1,iE]=1; lk,qk=l[keep],q[keep]
                a[keep,1:k+1]=X; a[iS,1:k+1]=-lk@X; a[keep,k+1]=qk; a[iS,k+1]=-lk@qk; b[0,keep]=lk; b[1:k+1,keep]=Y.T; b[1:k+1,iE]=-Y.T@qk; nm=['S']+[('k',j) for j in range(k)]+['E']
            else:
                if k==0: continue
                a=X; b=Y.T; nm=[('k',j) for j in range(k)]
            M1[r]=a; M2[r]=b; s_[r]={x:j for j,x in enumerate(nm)}
        N1.append(M1); N2.append(M2); st.append(s_)
    T=[]
    for y in range(W):
        t={}
        for (o,ra,rb),M in F.T[y].items():
            if ra in N2[y-1] and rb in N1[y]: t[o,ra,rb]=(N2[y-1][ra]@M@N1[y][rb]).astype(np.float32)
        T.append(t)
    return Op(st,T)
if __name__=='__main__':
    import sys,pickle,time,copy; import su2; t0=time.time(); S,F,p,c=pickle.load(open('gl1.pkl','rb')); setfield(S,F); n=S.W; say=lambda *a: print(*a,f'{time.time()-t0:.1f}s',flush=True); say('full field',S.size(),'%.7f'%(S.energy()/n),[sum(q.values()) for q in F.count])
    for tol in (1e-2,3e-3,1e-3,3e-4):
        G=squeeze(S,F,tol); Q=copy.copy(S); setfield(Q,G); say(tol,'channels',G.count[5],[sum(q.values()) for q in G.count],'entries',sum(M.size for t in G.T for M in t.values()),'energy %.7f'%(Q.energy()/n)); t1=time.time()
        if tol<=3e-3: Q=copy.deepcopy(Q); Q.sweep(); say('   one sweep %.2fs'%(time.time()-t1),'%.7f'%(Q.energy()/n)); Q.AL_=Q.AL; Z=copy.copy(Q); setfield(Z,F); say('   its energy in the full field %.7f'%(Z.energy()/n))
    t1=time.time(); S.sweep(); say('full field, one sweep %.2fs'%(time.time()-t1),'%.7f'%(S.energy()/n))
