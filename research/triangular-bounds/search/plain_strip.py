import numpy as np, math, time, sys
SQ=math.sqrt(3)/2
OPS=[np.array([[0,.5],[.5,0]]),np.array([[.5,0],[0,-.5]]),np.array([[0,.5],[-.5,0]])]   # Sx, Sz, i*Sy
def rot(delta): return np.array([[-.5,-SQ*delta,0],[SQ*delta,-.5,0],[0,0,-1.]])            # S.S' in the rotating frame
def partners(W,y):
    p=[(W,1)]
    if y>0: p.append((1,-1))
    if y<W-1: p.append((W-1,-1))
    return p
def on(O,A):
    B=np.empty_like(A); B[0]=O[0,0]*A[0]+O[0,1]*A[1]; B[1]=O[1,0]*A[0]+O[1,1]*A[1]; return B
def tl(B,X,A):
    if X is None: return B[0].T@A[0]+B[1].T@A[1]
    return B[0].T@(X@A[0])+B[1].T@(X@A[1])
def tr(B,X,A):
    if X is None: return B[0]@A[0].T+B[1]@A[1].T
    return (B[0]@X)@A[0].T+(B[1]@X)@A[1].T
def lin(c,M):
    r=0
    for a,b in zip(c,M):
        if a!=0: r=r+type(b[0,0])(a)*b
    return r
def ground(f,x,k):
    x=x/np.linalg.norm(x); V=[x]; al=[];be=[]
    for i in range(k):
        w=f(V[-1]); a=float(np.vdot(V[-1],w)); al.append(a)
        for v in V: w=w-np.vdot(v,w)*v
        b=float(np.linalg.norm(w))
        if b<1e-7 or i==k-1: break
        be.append(b); V.append(w/x.dtype.type(b))
    n=len(al); T=np.diag(al)
    for i in range(n-1): T[i,i+1]=T[i+1,i]=be[i]
    e,u=np.linalg.eigh(T); r=0
    for i in range(n): r=r+x.dtype.type(u[i,0])*V[i]
    r/=np.linalg.norm(r); return r if np.vdot(r,x)>=0 else -r
def isom(M):
    try: u,_,v=np.linalg.svd(M,full_matrices=False)
    except np.linalg.LinAlgError: u,_,v=np.linalg.svd(M.astype(np.float64),full_matrices=False)
    return (u@v).astype(M.dtype)
class Strip:
    """Uniform matrix-product state on an infinite strip of W rows, optimised by sweeps (heuristic; not trusted)."""
    def __init__(S,W,dt=np.float32,seed=0):
        S.W=W;S.dt=dt; r=np.random.default_rng(seed); m=2; A=[]
        for _ in range(W):
            a=.1*r.standard_normal((2,m,m)); a[0]+=np.eye(m); A.append(a)
        L=np.eye(m)
        for _ in range(100):
            S.AL=[]
            for a in A:
                M=L@a; q,L=np.linalg.qr(M.reshape(2*m,m)); g=np.sign(np.diag(L)); q=q*g; L=(L.T*g).T; L/=np.linalg.norm(L); S.AL.append(q.reshape(2,m,m))
        R=np.eye(m); S.C=[None]*W; S.AR=[None]*W
        for _ in range(100):
            for n in reversed(range(W)):
                S.C[n]=R; M=S.AL[n]@R; q,t=np.linalg.qr(M.transpose(0,2,1).reshape(2*m,m)); g=np.sign(np.diag(t)); q=q*g; t=(t.T*g).T
                S.AR[n]=q.reshape(2,m,m).transpose(0,2,1); R=t.T/np.linalg.norm(t)
        S.AL=[a.astype(dt) for a in S.AL];S.AR=[a.astype(dt) for a in S.AR];S.C=[a.astype(dt) for a in S.C]
        S.mom=np.zeros((W,3)); S.mom[:,1]=.3
        z=np.zeros((m,m),dt); S.Lh=z;S.Rh=z;S.Lo=[[z]*3 for _ in range(W)];S.Ro=[[z]*3 for _ in range(W)]
        S.right();S.left();S.right();S.left()
    def field(S,y):
        h=np.zeros(3)
        if y==0: h[:2]-=S.mom[-1,:2]
        if y==S.W-1: h[:2]-=S.mom[0,:2]
        return h
    def advL(S,y,Lh,Lo,A,B=None):
        W=S.W; B=A if B is None else B; OA=[on(O,A) for O in OPS]
        n=[[tl(B,None,o) for o in OA]]+[[tl(B,Lo[d-1][a],A) for a in range(3)] for d in range(1,W)]
        if Lh is None: return None,n
        h=S.field(y); H=tl(B,Lh,A)
        if h.any(): H=H+lin(h[:2],n[0][:2])
        for d,de in partners(W,y):
            M=rot(de)
            for b in range(3): H=H+tl(B,lin(M[:,b],Lo[d-1]),OA[b])
        return H,n
    def advR(S,y,Rh,Ro,A,B=None):
        W=S.W; B=A if B is None else B; OA=[on(O,A) for O in OPS]; o=[tr(B,None,x) for x in OA]; P=dict(partners(W,y)); n=[]
        z=np.zeros((B.shape[1],A.shape[1]),A.dtype)
        for d in range(1,W+1):
            l=[]
            for a in range(3):
                X=tr(B,Ro[d][a],A) if d<W else z
                if d in P: X=X+lin(rot(P[d])[a],o)
                l.append(X)
            n.append(l)
        if Rh is None: return None,n
        h=S.field(y); H=tr(B,Rh,A)
        if h.any(): H=H+lin(h[:2],o[:2])
        for a in range(3): H=H+tr(B,Ro[0][a],OA[a])
        return H,n
    def left(S):
        for y in range(S.W): S.Lh,S.Lo=S.advL(y,S.Lh,S.Lo,S.AL[y])
        C=S.C[-1]; e=np.vdot(C,S.Lh@C); S.Lh=S.Lh-e*np.eye(len(C),dtype=S.dt); return float(e)
    def right(S):
        S.Rs=[None]*S.W
        for y in reversed(range(S.W)): S.Rs[y]=(S.Rh,S.Ro); S.Rh,S.Ro=S.advR(y,S.Rh,S.Ro,S.AR[y])
        C=S.C[-1]; e=np.vdot(C,C@S.Rh.T); S.Rh=S.Rh-e*np.eye(len(C),dtype=S.dt)
    def hac(S,y,Lh,Lo,Rh,Ro):
        W=S.W; h=S.field(y); Lb=[0,0,0]
        for d,de in partners(W,y):
            M=rot(de)
            for b in range(3): Lb[b]=Lb[b]+lin(M[:,b],Lo[d-1])
        ro=[Ro[0][b].T for b in range(3)]; RT=[[Ro[d][a].T for a in range(3)] for d in range(W)]
        def f(x):
            r=Lh@x+x@Rh.T
            for d in range(1,W):
                for a in range(3): r+=(Lo[d-1][a]@x)@RT[d][a]
            if h.any(): r+=on(h[0]*OPS[0]+h[1]*OPS[1],x)
            for b in range(3): o=on(OPS[b],x); r+=Lb[b]@o+o@ro[b]
            return r
        return f
    def hc(S,Lh,Lo,Rh,Ro):
        def f(x):
            r=Lh@x+x@Rh.T
            for d in range(S.W):
                for a in range(3): r+=(Lo[d][a]@x)@Ro[d][a].T
            return r
        return f
    def sweep(S,k=3,kc=3,envs=1):
        for _ in range(envs): S.right()
        for _ in range(envs): S.left()
        Lh,Lo=S.Lh,S.Lo; mom=S.mom.copy()
        for y in range(S.W):
            Rh,Ro=S.Rs[y]
            AC=ground(S.hac(y,Lh,Lo,Rh,Ro),S.AL[y]@S.C[y],k)
            for a in range(2): mom[y,a]=np.vdot(AC,on(OPS[a],AC))
            C=ground(S.hc(*S.advL(y,Lh,Lo,S.AL[y]),Rh,Ro),S.C[y],kc)
            Cl=ground(S.hc(Lh,Lo,*S.advR(y,Rh,Ro,S.AR[y])),S.C[y-1],kc)
            _,l,r=AC.shape
            S.AL[y]=isom(AC.reshape(2*l,r)@C.T).reshape(2,l,r)
            S.AR[y]=isom(AC.transpose(0,2,1).reshape(2*r,l)@Cl).reshape(2,r,l).transpose(0,2,1)
            S.C[y]=C;S.C[y-1]=Cl
            Lh,Lo=S.advL(y,Lh,Lo,S.AL[y])
        C=S.C[-1]; S.Lh=Lh-np.vdot(C,Lh@C)*np.eye(len(C),dtype=S.dt); S.Lo=Lo; S.mom=mom
    def energy(S,envs=3):
        for _ in range(envs): e=S.left()
        return (e+S.mom[0,:2]@S.mom[-1,:2])/S.W
    def expand(S,m):
        W=S.W; S.right();S.right();S.left(); Lo=S.Lo; add=[]
        for y in range(W):
            n=(y+1)%W; AL,C,AR=S.AL[y],S.C[y],S.AR[n]; l,D=AL.shape[1:]; r=AR.shape[2]; k=min(m-D,2*l-D,2*r-D)
            NL=np.linalg.qr(AL.reshape(2*l,D),mode='complete')[0][:,D:]; NR=np.linalg.qr(AR.transpose(0,2,1).reshape(2*r,D),mode='complete')[0][:,D:]
            BL=NL.reshape(2,l,-1);BR=NR.reshape(2,r,-1).transpose(0,2,1)
            a=S.advL(y,None,Lo,AL@C,BL)[1]; b=S.advR(n,None,S.Rs[n][1],AR,BR)[1]
            G=sum(a[d][q]@b[d][q].T for d in range(W) for q in range(3)); u,_,v=np.linalg.svd(G,full_matrices=False)
            add.append((BL@u[:,:k],v[:k]@BR,k)); Lo=S.advL(y,None,Lo,AL)[1]
        nl,nr,nc=[],[],[]
        for y in range(W):
            kl,kr=add[y-1][2],add[y][2]; l,D=S.AL[y].shape[1:]
            X=np.zeros((2,l+kl,D+kr),S.dt); X[:,:l,:D]=S.AL[y]; X[:,:l,D:]=add[y][0]
            Y=np.zeros((2,l+kl,D+kr),S.dt); Y[:,:l,:D]=S.AR[y]; Y[:,l:,:D]=add[y-1][1]
            c=np.zeros((D+kr,D+kr),S.dt); c[:D,:D]=S.C[y]; nl.append(X);nr.append(Y);nc.append(c)
        k=add[-1][2]; pad=lambda X: np.pad(X,((0,k),(0,k)))
        S.AL,S.AR,S.C=nl,nr,nc; S.Lh=pad(S.Lh);S.Rh=pad(S.Rh);S.Lo=[[pad(x) for x in l] for l in S.Lo];S.Ro=[[pad(x) for x in l] for l in S.Ro]
def optimise(W,plan,log=print,**k):
    t=time.time(); S=Strip(W); 
    for _ in range(10): S.sweep()
    for m,n in plan:
        while S.AL[0].shape[1]<m: 
            D=S.AL[0].shape[1]; S.expand(min(m,2*D))
            for _ in range(2 if min(m,2*D)<m else 0): S.sweep(**k)
        for _ in range(n): S.sweep(**k)
        log(W,m,round(S.energy(),6),round(time.time()-t,1),flush=True)
    return S
