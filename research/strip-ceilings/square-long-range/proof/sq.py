"""Energy of infinite strips joined by a long-range commuting layer and two layers of 2x2 gates. NumPy and mpmath only."""
import numpy as np, math, itertools, time, sys
from mpmath import mp, mpf
mp.dps=40
def sgn(x,a): return -1 if (x+a)%2 else 1
class State:
    """uniform state of an infinite strip, one column a period, sites in the order (x,0),(x,1),...,(x+1,0),...
    dims[y]: list of (charge, size) of the bond after row y; A[y][s]: {right charge: (left charge, matrix)}, sum_s A_s^T A_s = 1"""
    def __init__(S,dims,A,dt=np.float64):
        S.H=len(A); S.dt=dt; S.dims=dims; S.off=[]; S.A=A
        for d in dims:
            o={}; m=0
            for q,k in d: o[q]=slice(m,m+k); m+=k
            S.off.append(o)
        S.D=[sum(k for _,k in d) for d in dims]; S.B={}
        # maps of one site, E -> sum O[s',s] B[s'] E B[s]^T, to the right (0) and to the left (1): per spin the blocks (out, in, matrix, transposed matrix)
        for y in range(S.H):
            l_,r_=S.off[y-1],S.off[y]
            S.B[y,1]=[[(l_[l],r_[r],np.ascontiguousarray(m,dt),np.ascontiguousarray(m.T,dt)) for r,(l,m) in A[y][s].items()] for s in (0,1)]
            S.B[y,0]=[[(r_[r],l_[l],np.ascontiguousarray(m.T,dt),np.ascontiguousarray(m,dt)) for r,(l,m) in A[y][s].items()] for s in (0,1)]
        S.fixed()
    def fixed(S,p=1e-8,tol=1e-15,n=5000):
        D=S.D[-1]; R=np.eye(D,dtype=np.float64)[None]/D
        for k in range(n):
            Q=R
            for y in reversed(range(S.H)): Q=S.plain(Q,y,1)
            Q=(1-p)*Q[0]+p*np.eye(D)/D; Q=(Q+Q.T)/2; Q/=np.trace(Q); d=abs(Q-R[0]).max(); R=Q[None]
            if d<tol: break
        S.R=R[0].astype(S.dt); S.its=k
    def mul(S,E,y,right,s):
        """E B_s^T for a stack E"""
        n=S.D[y-1] if right else S.D[y]; X=np.zeros(E.shape[:-1]+(n,),E.dtype)
        for o,i,m,mt in S.B[y,right][s]: np.matmul(E[...,i],mt,out=X[...,o])
        return X
    def lmul(S,X,y,right,s,Y=None):
        """B_s X, added to Y"""
        n=S.D[y-1] if right else S.D[y]; new=Y is None
        if new: Y=np.zeros(X.shape[:-2]+(n,X.shape[-1]),X.dtype)
        for o,i,m,mt in S.B[y,right][s]:
            if new: np.matmul(m,X[...,i,:],out=Y[...,o,:])
            else: Y[...,o,:]+=np.matmul(m,X[...,i,:])
        return Y
    def buffers(S,K):
        if getattr(S,'K',0)!=K: S.K=K; S.buf=[np.empty(K*max(S.D)**2,S.dt) for _ in range(5)]
        return S.buf
    def step(S,E,y,right,par=None,cs=None):
        """one site for a stack E (U,Q,D,D): result u continues environment par[u], turned by cos, sin = cs[u]; the spin is traced out"""
        U,Q,a,_=E.shape; m=S.D[y-1] if right else S.D[y]; K=1 if a>100 else 4; B0,B1=S.B[y,right]; par=range(U) if par is None else par; Y=np.empty((len(par),Q,m,m),E.dtype); kids=[[] for _ in range(U)]
        for u,p in enumerate(par): kids[p].append(u)
        b=S.buffers(K); X0,X1,W,V=[z[:K*a*m].reshape(K,a,m) for z in b[:4]]; T=b[4][:K*m*m].reshape(K,m,m); full0,full1=[sum(o.stop-o.start for o,_,_,_ in B)==m for B in (B0,B1)]; mm=np.matmul
        for p in range(U):
            for q in range(0,Q,K):
                e=E[p,q:q+K]; k=len(e); x0,x1,w,v,t=X0[:k],X1[:k],W[:k],V[:k],T[:k]
                if not full0: x0[:]=0
                if not full1: x1[:]=0
                for o,i,_,c in B0: mm(e[:,:,i],c,out=x0[:,:,o])
                for o,i,_,c in B1: mm(e[:,:,i],c,out=x1[:,:,o])
                for u in kids[p]:
                    z=Y[u,q:q+K]; z0,z1=x0,x1
                    if not full0: z[:]=0
                    if cs is not None: c,s=cs[u]; np.multiply(x0,c,out=w); np.multiply(x1,s,out=v); w+=v; z0=w
                    for o,i,c_,_ in B0: mm(c_,z0[:,i],out=z[:,o])
                    if cs is not None: np.multiply(x1,c,out=w); np.multiply(x0,s,out=v); w-=v; z1=w
                    for o,i,c_,_ in B1: r=t[:,o]; mm(c_,z1[:,i],out=r); r2=z[:,o]; r2+=r
        return Y
    def plain(S,E,y,right): return S.step(E[None] if E.ndim==3 else E,y,right).reshape(E.shape[:-2]+(S.D[y-1 if right else y],)*2)
class Couplings:
    """theta(dx,a,b) for a<=b, |dx|<=R, a,b<r; theta(dx,b,a) = (-1)^(dx+a+b) theta(dx,a,b)"""
    def __init__(S,R,r,table): S.R,S.r,S.t=R,r,table; S.memo={}
    def J(S,i,j):
        """J_ij = s_i theta(j-i), symmetric"""
        d=abs(j[0]-i[0]); a,b=i[1],j[1]
        if d>S.R or max(a,b)>=S.r: return 0.
        t=S.t.get((d,min(a,b),max(a,b)),0.); t=float(t)
        if a>b and (d+a+b)%2: t=-t
        return sgn(*i)*t
    def phase(S,i,j,k):
        """exp(-i k J_ij), rounded once"""
        J=S.J(i,j); key=(J,k)
        if key not in S.memo: t=mpf(J)*k; S.memo[key]=complex(float(mp.cos(t)),-float(mp.sin(t)))
        return S.memo[key]
def codes(p):
    c=np.zeros(len(p),np.int64)
    for k in range(p.shape[1]): c=c*3+p[:,k]+1
    return c
class Edge:
    """strings of one strip seen from one of its edges; sites (x,a), a = distance from the edge row"""
    def __init__(S,st,cp,edge): S.st,S.cp,S.edge=st,cp,edge; S.count=0
    def row(S,a): return a if S.edge=='b' else S.st.H-1-a
    def turn(S,site,flips,pats):
        """cos + i sin of the rotation exp(-2i sum_k d_k J Y) of a site for every pattern, None without coupling; and which flips matter"""
        z=np.ones(len(pats),complex); use=[]
        for k,f in enumerate(flips):
            if S.cp.J(f,site)==0.: continue
            w=S.cp.phase(f,site,2); z*=np.array([w.conjugate(),1.,w])[pats[:,k]+1]; use.append(k)
        return z,use
    def walk(S,env,sites,opens,flips,pats,right):
        """env = (E, idx, k): E (U,Q,D,D) environments, idx: which one every pattern uses, k: number of flips (from the left, or from the right) they depend on.
        rows of E: bra, columns: ket"""
        E,idx,k=env; st=S.st; n=len(flips)
        for x,y in sites:
            a=y if S.edge=='b' else st.H-1-y; site=(x,a); S.count+=E.shape[0]*E.shape[1]
            if site in opens:
                X=[st.mul(E,y,right,s) for s in (0,1)]; U,Q=E.shape[:2]; m=st.D[y-1] if right else st.D[y]; Y=np.empty((U,Q,4,m,m),E.dtype)
                for s in (0,1):
                    for t in (0,1): Y[:,:,2*s+t]=st.lmul(X[s],y,right,t)      # ket s, bra t
                E=Y.reshape(U,4*Q,m,m); continue
            z,use=S.turn(site,flips,pats)
            if not use: E=st.plain(E,y,right); continue
            k2=max(k,(n-min(use)) if right else max(use)+1)
            sub=pats[:,n-k2:] if right else pats[:,:k2]; _,first,inv=np.unique(codes(sub),return_index=True,return_inverse=True); par=idx[first]
            Y=st.step(E,y,right,par,[(E.dtype.type(z[i].real),E.dtype.type(z[i].imag)) for i in first])
            E,idx,k=Y,inv.reshape(-1),k2
        return E,idx,k
    def strings(S,opens,flips,pats,chunk=9):
        """F[p][s,s'] = <S| |s'><s| x prod_j exp(-2i sum_k d_k J_kj Y_j) |S>, s and s' over the open sites in the given order, Z basis"""
        st=S.st; H=st.H; R=S.cp.R; dt=st.dt; xs=[x for x,_ in flips]; lo=min([x-R for x in xs]+[x for x,_ in opens]); hi=max([x+R for x in xs]+[x for x,_ in opens]); xo=[x for x,_ in opens] or xs
        a,b=min(xo),max(xo); m=(a+b+1)/2; m=int(math.floor(m)); op=set(opens); P=len(pats); col=lambda r: [(x,y) for x in r for y in range(H)]; rev=lambda r: [(x,y) for x in reversed(r) for y in reversed(range(H))]
        L0=S.walk((np.eye(st.D[-1],dtype=dt)[None,None],np.zeros(P,int),0),col(range(lo,min(a+1,m))),op,flips,pats,0); R0=S.walk((st.R[None,None],np.zeros(P,int),0),rev(range(max(b,m),hi+1)),op,flips,pats,1)
        n=len(opens); order=sorted(opens,key=lambda q:(q[0],S.row(q[1]))); nl=sum(q[0]<m for q in opens); F=np.empty((P,4**nl,4**(n-nl)),np.float64)
        for c in range(0,P,chunk):
            q=np.arange(c,min(P,c+chunk)); pp=pats[q]; sub=lambda e:(lambda u,i:(e[0][u],i.reshape(-1),e[2]))(*np.unique(e[1][q],return_inverse=True))
            L=S.walk(sub(L0),col(range(min(a+1,m),m)),op,flips,pp,0); Rr=S.walk(sub(R0),rev(range(m,max(b,m))),op,flips,pp,1)
            for i in range(len(q)): F[c+i]=L[0][L[1][i]].reshape(4**nl,-1)@Rr[0][Rr[1][i]].reshape(4**(n-nl),-1).T
        F=F.reshape([P]+[2,2]*n); pos=order[:nl]+order[nl:][::-1]; ax=[1+2*pos.index(o) for o in opens]; return F.transpose([0]+ax+[q+1 for q in ax]).reshape(P,2**n,2**n)
    def all(S,opens,flips):
        """F for all patterns; the opposite pattern gives the transpose"""
        n=len(flips); pats=np.array(list(itertools.product((-1,0,1),repeat=n)),int).reshape(-1,n); mid=list(range(1,n-1))+[0]+([n-1] if n>1 else []); key=codes(pats[:,mid]); half=pats[np.argsort(key)][:(3**n+1)//2]
        F=S.strings(opens,flips,half); out=np.empty((3**n,)+F.shape[1:]); out[codes(half)]=F; out[codes(-half)]=F.transpose(0,2,1); return out
def kron(l):
    r=np.ones((1,1))
    for m in l: r=np.kron(r,m)
    return r
def signs(n): return np.array(list(itertools.product((1,-1),repeat=n))).reshape(-1,n)
def density(F1,F2,cp,C1,C2,far=None):
    """density matrix of the open sites C1 (first strip, X) and C2 (second strip, Y) after U1, in the Z basis; F1 = strings on strip one for flips on C2.
    far = (strip, index, factor): a flip of that open site also turns the strip beyond the other edge, a factor"""
    n1,n2=len(C1),len(C2); d1,d2=2**n1,2**n2; h=1/math.sqrt(2); Y=h*np.array([[1,1],[1j,-1j]])
    B1,B2=kron([Y]*n1),kron([Y]*n2); f1=B1.conj().T@F1@B1; f2=B2.conj().T@F2@B2
    a,b=signs(n1),signs(n2); ph=np.ones((d1,d2),complex)
    for i,u in enumerate(C1):
        for j,v in enumerate(C2): w=cp.phase(u,v,1); ph*=np.where(a[:,None,i]*b[None,:,j]==1,w,np.conj(w))
    ca=codes(((a[:,None]-a[None])//2).reshape(-1,n1)).reshape(d1,d1); cb=codes(((b[:,None]-b[None])//2).reshape(-1,n2)).reshape(d2,d2)
    # M[a,a',b,b'] = f1[(b-b')/2][a,a'] f2[(a-a')/2][b,b'] ph[a,b] ph[a',b']^*
    M=f1[cb].transpose(2,3,0,1)*f2[ca]*ph[:,None,:,None]*ph.conj()[None,:,None,:]
    if far is not None:
        k,i,f=far
        if k==0: M*=np.where(a[:,None,i]==a[None,:,i],1.,f)[:,:,None,None]
        else: M*=np.where(b[:,None,i]==b[None,:,i],1.,f)[None,None]
    V1=kron([h*np.array([[1,1],[sgn(*u),-sgn(*u)]]) for u in C1]); V2=B2
    M=np.tensordot(V1,M,(1,0)); M=np.tensordot(V1.conj(),M,(1,1)).transpose(1,0,2,3); M=np.tensordot(M,V2,(2,1)); M=np.tensordot(M,V2.conj(),(2,1))      # s,s',t,t'
    return M.transpose(0,2,1,3).reshape(d1*d2,d1*d2)
def conjugate(g,r,q,n):
    """g r g^T, g on the qubits q of n"""
    k=len(q); t=r.reshape([2]*(2*n)); G=g.reshape([2]*(2*k))
    for z in (0,n):
        w=[z+i for i in q]; t=np.tensordot(G,t,(list(range(k,2*k)),w)); rest=[i for i in range(2*n) if i not in w]; t=t.transpose([(w+rest).index(i) for i in range(2*n)])
    return t.reshape(2**n,2**n)
def keep(r,n,k):
    """reduced density of the qubits k"""
    t=r.reshape([2]*(2*n)); l=list(range(2*n))
    for i in range(n):
        if i not in k: l[n+i]=l[i]
    return np.einsum(t,l,[l[i] for i in k]+[l[n+i] for i in k]).reshape(2**len(k),2**len(k))
HB=np.array([[-1,0,0,-2],[0,1,0,0],[0,0,1,0],[-2,0,0,-1]])/4.      # (-XX + YY - ZZ)/4
def bond(r,n,i,j): return float((keep(r,n,[i,j])*HB).sum())
def seam(st,cp,edge,g,log=None,other=None):
    """energy of the bonds that one seam touches, both strips, two columns"""
    E=Edge(st,cp,edge); p0,p1=g; t0=time.time(); c4=[(x,0) for x in range(4)]; c6=[(x,0) for x in range(6)]; out=0.; parts={}
    F=E.all(c6,c6); t1=time.time(); r=density(F,F,cp,c6,c6); im=abs(r.imag).max(); r=r.real; tr=np.trace(r); q=lambda x,n: [x,x+1,n+x,n+x+1]
    r=keep(conjugate(p0,r,q(0,6),12),12,[1,2,3,4,5,7,8,9,10,11]); r=keep(conjugate(p0,r,[3,4,8,9],10),10,[0,1,2,3,5,6,7,8]); r=conjugate(p0,r,[1,2,5,6],8); r=conjugate(p1,conjugate(p1,r,[0,1,4,5],8),[2,3,6,7],8)
    parts['between']=bond(r,8,1,2)+bond(r,8,5,6)
    if log: log('big',f'{t1-t0:.1f}s density {time.time()-t1:.1f}s','trace-1 %.1e imag %.1e'%(tr-1,im),'matrices',E.count)
    for x in (1,2):
        f=1. if other is None or st.H-2>=other.r else float(Edge(st,other,'b' if edge=='t' else 't').strings([],[(x,st.H-2)],np.array([[1]]))[0,0,0])
        c5=c4+[(x,1)]; Fa=E.all(c5,c4); Fb=E.all(c4,c5)
        for lower in (True,False):
            r=(density(Fa,Fb,cp,c5,c4,(0,4,f)) if lower else density(Fb,Fa,cp,c4,c5,(1,4,f))).real      # first strip's sites first
            u=[0,1,2,3] if lower else [0,1,2,3]; v=[5,6,7,8] if lower else [4,5,6,7]; e=4 if lower else 8; w=lambda x: [u[x],u[x+1],v[x],v[x+1]]
            r=conjugate(p1,conjugate(p0,conjugate(p0,r,w(0),9),w(2),9),w(1),9); k=f'vert{x}'+'lu'[1-lower]; parts[k]=bond(r,9,(u if lower else v)[x],e)
            if x==1 and lower: parts['seam']=bond(r,9,u[1],v[1])+bond(r,9,u[2],v[2]); parts['inside']=bond(r,9,u[1],u[2])+bond(r,9,v[1],v[2])
    if log: log('all',f'{time.time()-t0:.1f}s','matrices',E.count,parts)
    return sum(parts.values()),parts
def rest(st,cps):
    """bonds off the edge rows, one column"""
    H=st.H; E=0.; ed={e:Edge(st,cps[e],e) for e in 'tb'}
    for y in range(1,H-1):
        for i,j in [((0,y),(1,y))]+([((0,y),(0,y+1))] if y<H-2 else []):
            r=ed['b'].strings([i,j],[],np.zeros((1,0),int))[0]; X=np.array([[0,1],[1,0]]); Z=np.diag([1,-1]); yy=-np.kron([[0,1],[-1,0]],[[0,1],[-1,0]]); f=1.
            for e in 'tb':
                k=[(x,H-1-b if e=='t' else b) for x,b in (i,j)]
                if min(k[0][1],k[1][1])<cps[e].r: f*=float(ed[e].strings([],k,np.array([[1,-1]]))[0,0,0])
            E+=(float((r*yy).sum())-f*float((r*(np.kron(X,X)+np.kron(Z,Z))).sum()))/4
    return E
def energy(st,cps,gates,log=None):
    e={k:seam(st,cps[k],k,gates[k],log,cps['b' if k=='t' else 't'])[0] for k in 'tb'}; r=rest(st,cps); return (r+(e['t']+e['b'])/4)/st.H,e,r
def load(path,dt=np.float64):
    import pickle; sys.path.insert(0,'/home/user/lr'); sys.path.insert(0,'/home/user/sq'); from e2 import gate
    S,cps,gs,lay=pickle.load(open(path,'rb')); H=S.W
    st=State([sorted(S.dims(y).items()) for y in range(H)],orth([[{c:(r,np.asarray(m,np.float64)) for c,(r,m) in S.AL[y][s].items()} for s in (0,1)] for y in range(H)]),dt)
    return st,{e:Couplings(cps[e].R,cps[e].r,{k:float(v) for k,v in zip(cps[e].keys,cps[e].v)}) for e in 'tb'},{e:[gate(v).numpy() for v in gs[e]] for e in 'tb'}
def orth(A):
    """isometries, block by block"""
    for a in A:
        for c in set(a[0])|set(a[1]):
            p=[(s,a[s][c][1]) for s in (0,1) if c in a[s]]; M=np.concatenate([m for _,m in p]); q,r=np.linalg.qr(M); q=q*np.sign(np.diag(r)); i=0
            for s,m in p: a[s][c]=(a[s][c][0],q[i:i+len(m)]); i+=len(m)
    return A
if __name__=='__main__':
    t0=time.time(); st,cps,g=load(sys.argv[1],np.float32 if '32' in sys.argv else np.float64); print('D',st.D,'fixed point',st.its,f'{time.time()-t0:.1f}s'); print(energy(st,cps,g,lambda *a:print(*a,flush=True)),f'{time.time()-t0:.1f}s')
