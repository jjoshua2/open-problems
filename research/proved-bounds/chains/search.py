"""Search for a lower bound on a chain by coarse graining.  See README.md.  Floating point only: proof.py checks the result.
usage: python3 search.py J2 D levels seconds solution.npz     needs state_J2_D.npz from state.py"""
import sys, time, numpy as np
def maps(A,q,K):
    """whitened L_k (s,V_k)->V_{k+1}, R_k (V_k,s)->V_{k+1}, charges of V_k (doubled S^z)"""
    D=len(q); a=A.transpose(1,0,2)            # l s r
    W=A.transpose(1,2,0).reshape(D*D,2)       # W_1: (l r) x s
    G=W@W.T; qv=(q[None]-q[:,None]).ravel()   # charge of (l,r): q_r-q_l
    def white(G):
        B=[];Q=[]
        for c in np.unique(qv):
            i=np.nonzero(qv==c)[0]; e,v=np.linalg.eigh(G[np.ix_(i,i)])
            for x,u in zip(e[::-1],v.T[::-1]):
                if x>1e-11*np.trace(G): t=np.zeros(D*D); t[i]=u; B.append((t/np.sqrt(x),t*np.sqrt(x))); Q.append(c)
        return np.array([b[0] for b in B]),np.array([b[1] for b in B]).T,np.array(Q)
    M,Ki,Q=white(G); out=[]; Qs=[Q]; first=M@W; Ks=[Ki]
    for k in range(1,K):
        # new raw W = A^s W_k (left) = W_k A^s (right)
        T=Ki.reshape(D,D,-1)
        Lr=np.einsum('sax,xbv->abvs',A,T).transpose(0,1,3,2).reshape(D*D,-1)     # (l r) x (s v)
        Rr=np.einsum('axv,sxb->abvs',T,A).reshape(D*D,-1)                        # (l r) x (v s)
        G=Lr@Lr.T; f=np.trace(G); M,Ki,Q=white(G/f); r=f**-.5
        out.append((M@Lr*r,M@Rr*r)); Qs.append(Q); Ks.append(Ki)
    return first,out,Qs,Ks
class SDP:
    def __init__(s,J2,A,q,K):
        s.K=K; s.first,s.LR,s.Q,s.Ks=maps(A,q,K); s.mps=(A,len(q)); s.d=[len(x) for x in s.Q]
        S2=np.zeros((4,4)); S2[:]=0
        P=np.eye(4)[[0,2,1,3]]; I=np.eye(2); S2=P/2-np.eye(4)/4
        P13=np.einsum('af,be,cd->abcdef',I,I,I).reshape(8,8)
        h=np.kron(S2,I)/2+np.kron(I,S2)/2+J2*(P13/2-np.eye(8)/4)
        F=np.kron(np.kron(I,s.first),I)      # V_1 basis is a rotation of the spin
        s.h=F@h@F.T; assert s.d[0]==2 and np.allclose(s.first@s.first.T,np.eye(2))
        s.blocks=[]
        for Q in s.Q:
            t=(np.array([1,-1])[:,None,None]+Q[None,:,None]+np.array([1,-1])[None,None]).ravel()
            s.blocks.append([np.nonzero(t==c)[0] for c in np.unique(t)])
        s.f=s.first
    # y = (lam, Z, X[1..], Y[1..]); X_k (s,V_k), Y_k (V_k,s)
    def up(s,k,X,Y):  # contributions to level k (0-based) from X_{k+1},Y_{k+1}
        L,R=s.LR[k]; d,e=s.d[k],s.d[k+1]
        x=X.reshape(2,e,2,e).transpose(0,2,1,3); a=(R.T@x@R).transpose(0,2,1,3).reshape(4*d,4*d)      # s,(v s'),t,(w t')
        y=Y.reshape(e,2,e,2).transpose(1,3,0,2); b=(L.T@y@L).transpose(2,0,3,1).reshape(4*d,4*d)
        return a+b
    def At(s,y):      # sum y_i A_i with sign so that S = C - At(y)
        lam,Z,X,Y=y; I=np.eye(2); out=[]
        for k in range(s.K):
            d=s.d[k]
            if k==0: M=lam*np.eye(8)-np.kron(Z,I)+np.kron(I,s.rot(Z))
            else:
                M=np.zeros((4*d,4*d)); M[::2,::2]=X[k]; M[1::2,1::2]=X[k]; M[:2*d,:2*d]+=Y[k]; M[2*d:,2*d:]+=Y[k]
            if k+1<s.K: M=M-s.up(k,X[k+1],Y[k+1])
            out.append(M)
        return out
    def rot(s,Z): # Z acts on (s, V1); as an operator on (V1, s) of the shifted pair
        U=np.kron(s.f,np.eye(2))@np.kron(np.eye(2),s.f).T; return U@Z@U.T
    def rotT(s,Z):
        U=np.kron(s.f,np.eye(2))@np.kron(np.eye(2),s.f).T; return U.T@Z@U
    def A(s,W):
        X=[None]*s.K;Y=[None]*s.K
        for k in range(s.K):
            d=s.d[k]; w=W[k]; tr=w[::2,::2]+w[1::2,1::2]; tl=w[:2*d,:2*d]+w[2*d:,2*d:]
            if k==0: lam=np.trace(W[0]); Z=-tr+s.rotT(tl)
            else: X[k]=X[k]+tr; Y[k]=Y[k]+tl
            if k+1<s.K:
                L,R=s.LR[k]; e=s.d[k+1]
                w=W[k].reshape(2,2*d,2,2*d).transpose(0,2,1,3); X[k+1]=-(R@w@R.T).transpose(0,2,1,3).reshape(2*e,2*e)
                w=W[k].reshape(2*d,2,2*d,2).transpose(1,3,0,2); Y[k+1]=-(L@w@L.T).transpose(2,0,3,1).reshape(2*e,2*e)
        return [lam,Z,X,Y]
    def vec(s,y): return np.concatenate([[y[0]],y[1].ravel()]+[x.ravel() for x in y[2][1:]]+[x.ravel() for x in y[3][1:]])
    def unvec(s,v):
        i=17; X=[None];Y=[None]
        for T in (X,Y):
            for k in range(1,s.K): n=2*s.d[k]; T.append(v[i:i+n*n].reshape(n,n)); i+=n*n
        return [v[0],v[1:17].reshape(4,4),X,Y]
    def AAt(s,v): return s.vec(s.A(s.At(s.unvec(v))))
    def solve(s,r,v,tol):
        r0=np.linalg.norm(r); z=r-s.AAt(v)-1e-9*v; p=z.copy(); rz=z@z; stop=.1*rz**.5
        for it in range(200):
            if rz**.5<=stop: break
            q=s.AAt(p)+1e-9*p; a=rz/(p@q); v=v+a*p; z=z-a*q; n=z@z; p=z+n/rz*p; rz=n
        s.cg=it; return v
    def eig(s,k,M):
        P=np.zeros_like(M); lo=9e9
        for b in s.blocks[k]:
            i=np.ix_(b,b); e,u=np.linalg.eigh((M[i]+M[i].T)/2); lo=min(lo,e[0]); u=u*np.sqrt(np.maximum(e,0)); P[i]=u@u.T
        return P,lo
    def bound(s,y):
        T=s.At(y); lo=0
        for k in range(s.K):
            M=(s.h if k==0 else 0)-T[k]; lo+=min(0,s.eig(k,M)[1])
        return y[0]+lo
    def guess(s):  # the coarse-grained reduced states of the MPS itself
        A,D=s.mps; a=np.eye(D); b=np.eye(D); W=[]
        def fix(F,a):
            for _ in range(4000): a=F(a); a/=np.trace(a)
            c=F(a); l=np.sqrt(np.trace(F(c))/np.trace(a)); return a+c/l
        a=fix(lambda a:np.einsum('sab,ac,scd->bd',A,a,A,optimize=True),a); b=fix(lambda b:np.einsum('sab,bc,sdc->ad',A,b,A,optimize=True),b)
        ea,ua=np.linalg.eigh(a); eb,ub=np.linalg.eigh(b); a=ua*np.sqrt(np.maximum(ea,0)); b=ub*np.sqrt(np.maximum(eb,0))
        for K in s.Ks:
            T=np.einsum('xm,sxl,lrv,try,yn->svtmn',a,A,K.reshape(D,D,-1),A,b,optimize=True); T=T.reshape(-1,D*D); w=T@T.T; W.append(w/np.trace(w))
        return W
    def run(s,secs,mu=1.,v=None,ex=0):
        t0=time.time(); n=[4*d for d in s.d]; C=[s.h]+[np.zeros((m,m)) for m in n[1:]]
        W=s.guess(); print('guess residual',np.linalg.norm(s.vec(s.A(W))-np.eye(1,nv0:=17+2*sum((2*d)**2 for d in s.d[1:]))[0]),'energy',np.sum(W[0]*s.h)); S=[np.zeros((m,m)) for m in n]; nv=17+2*sum((2*d)**2 for d in s.d[1:])
        v=np.zeros(nv) if v is None else v; b=np.zeros(nv); b[0]=1; best=-9; it=0
        while time.time()-t0<secs:
            r=(b-s.vec(s.A(W)))*mu+s.vec(s.A([c-x for c,x in zip(C,S)]))
            v=s.solve(r,v,min(1e-3,1e-2/(1+it))if it<100 else 1e-5); y=s.unvec(v); T=s.At(y); pr=0;du=0
            for k in range(s.K):
                V=C[k]-T[k]-mu*W[k]; P,_=s.eig(k,V); Wn=(P-V)/mu; W[k]=W[k]+1.6*(Wn-W[k]); 
                du+=np.sum((P-S[k])**2); S[k]=P
            it+=1
            if it%20==0:
                gap=s.vec(s.A(W))-b; pr=np.linalg.norm(gap); dd=np.sqrt(sum(np.sum((C[k]-T[k]-S[k])**2) for k in range(s.K)))
                B=s.bound(y); 
                if B>best: best=B; s.y=y
                if it%100==0: np.savez(sys.argv[5],v=s.vec(s.y),W=np.array(W,dtype=object),mu=mu,best=best) if len(sys.argv)>5 else 0; print(it,'lam',round(y[0],7),'bound',round(best,7),'res %.1e %.1e mu %.2g cg %d %.0fs'%(pr,dd,mu,s.cg,time.time()-t0),flush=True)
                if pr>3*dd: mu*=1.5
                elif dd>pr: mu*=.7
        return best
if __name__=='__main__':
    z=np.load(f'state_{sys.argv[1]}_{sys.argv[2]}.npz'); s=SDP(float(sys.argv[1]),z['A'],z['q'],int(sys.argv[3])); print('dims',s.d,'upper',z['e'])
    v=np.random.default_rng(0).normal(size=17+2*sum((2*d)**2 for d in s.d[1:])); W=[np.random.default_rng(k).normal(size=(4*d,4*d)) for k,d in enumerate(s.d)]
    a=s.vec(s.A(W))@v; b=sum(np.sum(x*y) for x,y in zip(W,s.At(s.unvec(v)))); print('adjoint',a-b)
    s.run(float(sys.argv[4]))
