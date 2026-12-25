"""The strip in the field of the seam, without any fit: the derivative of the energy with respect to the strip's densities is written in the basis of spin paths and
turned into a matrix-product operator with total-spin labels. path(key) -> expectation values by path; Field(...) -> operator for su2.Strip."""
import sys; sys.path.insert(0,'/home/user/kag')
import numpy as np, math, torch, su2, cert
T64=torch.float64
class Paths(cert.Channel):
    """float version of cert.Channel: expectation values of all spin paths on a set of sites"""
    def __init__(S,AL,dt=np.float64):
        S.W=len(AL); S.cache={}; S.A=[{k:m.astype(dt) for k,m in a.items()} for a in AL]; S.eps=[0.]*S.W; S.D=[{k:m.shape[1] for (j,k),m in a.items()} for a in S.A]; S.full=1; S.start=0.; D=S.D[-1]
        q={k:np.eye(m,dtype=dt)*dt((k+1)/sum((j+1)*x for j,x in D.items())) for k,m in D.items()}
        for it in range(300):
            o=q
            for y in reversed(range(S.W)):
                n={}
                for (j,k),a in S.A[y].items(): Z=a@q[k]@a.T; n[j]=n[j]+Z if j in n else Z
                q=n
            t=sum(np.trace(m) for m in q.values()); q={k:(m+m.T)/2/t for k,m in q.items()}; d=math.sqrt(sum(float(np.sum((q[k]-o[k])**2)) for k in q))
            if d<(1e-12 if dt==np.float64 else 5e-7): break
        S.rho=q
    def values(S,key):
        """{h: matrix (left path, right path)} and the path labels"""
        n=len(key); nl=n//2; cut=key[nl]; L,_,pL=S.half(False,key[:nl],cut); R,_,pR=S.half(True,key[nl:][::-1],cut-1); out={}
        for h in L:
            if h not in R: continue
            ks=[k for k in L[h] if k in R[h]]
            if not ks: out[h]=np.zeros((len(pL[h]),len(pR[h]))); continue
            out[h]=np.concatenate([L[h][k].reshape(-1,L[h][k].shape[2]) for k in ks]).T@np.concatenate([R[h][k].reshape(-1,R[h][k].shape[2]) for k in ks])
        for q in [q for q in S.cache if len(q[1])>1]: del S.cache[q]
        return out,pL,pR
cert.product=lambda A,B: (A@B,0.)
_ops={}
def operators(pL,pR,nl,nr):
    k=(nl,nr)
    if k not in _ops:
        OL,OR=cert.path_ops(pL,False),cert.path_ops(pR,True)
        cl={h:np.array([2.**(nl-2*sum(o=='S' for _,o in q)) for q in pL[h]]) for h in pL}; cr={h:np.array([2.**(nr-2*sum(o=='S' for _,o in q)) for q in pR[h]]) for h in pR}
        _ops[k]=({h:torch.tensor(OL[h]/cl[h][:,None,None,None]) for h in OL},{h:torch.tensor(OR[h]/cr[h][:,None,None,None]) for h in OR},pL,pR,{h:np.sqrt(cl[h])*2**(nl/2) for h in cl},{h:np.sqrt(cr[h])*2**(nr/2) for h in cr})
    return _ops[k]
def density(E,ops,n):
    """torch: density (one leg 2*bra+ket per site) from path values, differentiable"""
    OL,OR=ops[:2]; nl=n//2; rho=0
    for h,e in E.items(): x=torch.tensordot(OL[h],e,([0],[0])); a,b,m,j=x.shape; y=OR[h]; rho=rho+torch.tensordot(x,y,([2,3],[3,0]))      # bra l, ket l, bra r, ket r
    p=[q for i in range(nl) for q in (i,nl+i)]+[2*nl+q for i in range(n-nl) for q in (i,n-nl+i)]; return rho.reshape([2]*(2*n)).permute(p).reshape([4]*n)
class Field:
    """operator: plain bonds {(p,q): coupling} plus clusters [(key, {h: coefficient matrix}, pL, pR)]; same interface as su2.Mpo"""
    def __init__(S,W,plain,clusters,tol=1e-4):
        S.W=W; tr=[[] for _ in range(W)]; S.kept=[]
        def cell(y,a,ra,b,rb,o,c): tr[y%W].append((a,ra,b,rb,o,c))
        for (p,q),c in plain.items():
            m=p//W*W; p,q=p-m,q-m; key=('b',p,q); st=[key+(i,) for i in range(q-p)]; cell(p,'S',0,st[0],2,'S',1.)
            for i in range(1,q-p): cell(p+i,st[i-1],2,st[i],2,'I',1.)
            cell(q,st[-1],2,'E',0,'S',float(c)*su2.C2)
        for num,(key,co,pL,pR) in enumerate(clusters):
            m=key[0]//W*W; key=[k-m for k in key]; n=len(key); nl=n//2; top=max(np.linalg.norm(c) for c in co.values()); cut={}
            U,V={},{}
            for h,c in co.items():
                u,s,v=np.linalg.svd(c,full_matrices=False); k=int((s>tol*top).sum())
                if k: U[h]=u[:,:k]*np.sqrt(s[:k]); V[h]=v[:k].T*np.sqrt(s[:k])
            S.kept.append({h:u.shape[1] for h,u in U.items()})
            name=lambda i,h,b: ('c',num,i,h,b)       # state after site i of the cluster
            def split(X,paths,left):
                """X {h: (paths, channels)} at one site -> transfer at that site and X one site further out"""
                prev={}; T=[]; idx={}
                for h,x in X.items():
                    for i,q in enumerate(paths[h]): r=q[-2][0] if len(q)>1 else 0; idx.setdefault(r,{}).setdefault(q[:-1],[]).append((h,q[-1][1],i))
                P={}; Y={}
                for r,g in idx.items():
                    lab=sorted(g); cols=[(h,o,a) for h in X for o in 'IS' for a in range(X[h].shape[1])]; pos={c:j for j,c in enumerate(cols)}; M=np.zeros((len(lab),len(cols)))
                    for i,l in enumerate(lab):
                        for h,o,j in g[l]: M[i,[pos[h,o,a] for a in range(X[h].shape[1])]]=X[h][j]
                    u,s,v=np.linalg.svd(M,full_matrices=False); k=max(1,int((s>1e-3*tol*top**.5).sum())) if len(lab)>1 else 1
                    if len(lab)==1: Y[r]=np.ones((1,1)); B=M
                    else: Y[r]=u[:,:k]*s[:k]; B=v[:k]
                    P[r]=lab
                    for b in range(len(B)):
                        for j,(h,o,a) in enumerate(cols):
                            if abs(B[b,j])>1e-12: T.append((r,b,h,a,o,B[b,j]))
                return T,Y,P
            X,paths=U,pL
            for i in range(nl-1,-1,-1):
                T,Y,P=split(X,paths,True)
                for r,b,h,a,o,c in T: cell(key[i],('c',num,i,'in',r,b) if i else 'S',r,('c',num,i,'out',h,a),h,o,c)
                if i:
                    for r in Y:
                        for b in range(Y[r].shape[1]):      # passive sites between
                            for p in range(key[i-1]+1,key[i]): cell(p,('c',num,i-1,'out',r,b) if p==key[i-1]+1 else ('p',num,i,p-1,r,b),r,('p',num,i,p,r,b) if p<key[i]-1 else ('c',num,i,'in',r,b),r,'I',1.)
                            if key[i-1]+1==key[i]: S.alias=getattr(S,'alias',{}); S.alias['c',num,i,'in',r,b]=('c',num,i-1,'out',r,b)
                X,paths=Y,P
            X,paths=V,pR; ends=[]
            for i in range(nl,n):
                T,Y,P=split(X,paths,False)
                for r,b,h,a,o,c in T: cell(key[i],('c',num,i,'in',h,a),h,('c',num,i,'out',r,b) if i<n-1 else 'E',r,o,c)
                if i<n-1:
                    for r in Y:
                        for b in range(Y[r].shape[1]):
                            for p in range(key[i]+1,key[i+1]): cell(p,('c',num,i,'out',r,b) if p==key[i]+1 else ('p',num,i+1,p-1,r,b),r,('p',num,i+1,p,r,b) if p<key[i+1]-1 else ('c',num,i+1,'in',r,b),r,'I',1.)
                            if key[i]+1==key[i+1]: S.alias=getattr(S,'alias',{}); S.alias['c',num,i+1,'in',r,b]=('c',num,i,'out',r,b)
                X,paths=Y,P
            for h in U:      # the cut in the middle
                for a in range(U[h].shape[1]):
                    for p in range(key[nl-1]+1,key[nl]): cell(p,('c',num,nl-1,'out',h,a) if p==key[nl-1]+1 else ('p',num,nl,p-1,h,a),h,('p',num,nl,p,h,a) if p<key[nl]-1 else ('c',num,nl,'in',h,a),h,'I',1.)
                    if key[nl-1]+1==key[nl]: S.alias=getattr(S,'alias',{}); S.alias['c',num,nl,'in',h,a]=('c',num,nl-1,'out',h,a)
        al=getattr(S,'alias',{}); f=lambda s: al.get(s,s)
        for y in range(W): cell(y,'S',0,'S',0,'I',1.); cell(y,'E',0,'E',0,'I',1.)
        rank=[{} for _ in range(W)]      # states on the bond after row y
        for y in range(W):
            for a,ra,b,rb,o,c in tr[y]: rank[y][f(b)]=rb; rank[y-1][f(a)]=ra
        S.st=[]
        for y in range(W):
            g={}
            for s,r in rank[y].items(): g.setdefault(r,[]).append(s)
            S.st.append({r:{b:i for i,b in enumerate(sorted(v,key=lambda q:(q!='S',q=='E',repr(q))))} for r,v in sorted(g.items())})
        S.T=[]
        for y in range(W):
            t={}
            for a,ra,b,rb,o,c in tr[y]:
                M=t.setdefault((o,ra,rb),np.zeros((len(S.st[y-1][ra]),len(S.st[y][rb])),np.float32)); M[S.st[y-1][ra][f(a)],S.st[y][rb][f(b)]]+=c
            S.T.append(t)
        S.count=[{r:len(v) for r,v in s.items()} for s in S.st]
