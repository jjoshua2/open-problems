
# ============================================ PROOF, PART ONE: EXPECTATION VALUES OF THE STRIP (trusted) ============================================
DT=np.float64; EPS=2.0**-53
def gam(n): return 1.01*(n+12)*EPS          # rounding of a matrix product with inner length n; 12 covers a scalar factor and up to eight additions
def nf(x): return float(np.linalg.norm(x))*(1+1e6*EPS)
def norms(m): return np.sqrt(np.einsum('acb,acb->c',m,m))*(1+1e6*EPS)          # Frobenius norm of every channel of (m1,channels,m)
# site operators: rank, charge, {(bra, ket): (number in OPS or -1, coefficient)}; -1 is the identity with the Jordan-Wigner sign
SOP={a:(k,s1-s2,{(s1,s2):(a,1.)}) for a,(s1,s2,k) in enumerate(OPS)}; SOP[-1]=(0,0,{(s,s):(-1,1.) for s in (0,1,2)}); ALL=range(10)
SOP['C']=(1,1,{(1,0):(4,C4),(2,1):(5,C5)}); SOP['D']=(1,-1,{(0,1):(6,D6),(1,2):(7,D7)})
@lru_cache(None)
def growth(a,K,K1,right):
    """components of a multiplet of rank K have norm at most one; bound for the components of rank K1 after a site with operator a.
    Every component of a site operator has at most one element in a row or column, so its norm is its largest element"""
    if a==-1: return 1.
    k=SOP[a][0]; t=[np.abs(m).max() for m in COMP[a]]; return (1+1e-12)*max(sum((abs(cg(K1,mu,k,n,K,mu+n)) if right else abs(cg(K,mu-n,k,n,K1,mu)))*t[z] for z,n in enumerate(ms(k))) for mu in ms(K1))
class Proof:
    """Expectation values in the strip state, with error bounds. An operator that leads from bond states b to b1 is stored by reduced blocks x(b1,b):
    X_mu = x nu tau_mu. Left objects are operators on the sites before a bond, right objects the dual ones: W_mu = (y / nu) tau_mu is the partial trace
    of the density with operators on the sites after the bond. Then sum over mu of Tr X_mu W_mu = sum over blocks of x.y.
    Layout {(charge,rank): (labels, {(b1,b): [m1,channel,m]}, errors, sizes)}. For every channel: a bound on the error of each component mu and one on its exact size, in
    spectral norm (left) or trace norm (right). Labels are paths ((operator, rank after it), ...), read from left to right."""
    def __init__(S,A,C,N,log=say):
        S.n=n=2*W; S.N=N; S.A=[]; S.iso=[]; S.memo={}
        for a in A:
            out={}; d=0.
            for r,ls in grp(a,1).items():
                ls.sort(); M=np.concatenate([a[l,r] for l in ls]).astype(DT)
                for _ in (0,1): M=M@(DT(1.5)*np.eye(M.shape[1],dtype=DT)-DT(.5)*(M.T@M))
                d=max(d,nf(M.T@M-np.eye(M.shape[1],dtype=DT))+gam(len(M))*nf(M)**2); x=0
                for l in ls: m=len(a[l,r]); out[l,r]=M[x:x+m].copy(); x+=m
            S.A.append(out); S.iso.append(d)          # distance to the exact isometry (polar factor), which defines the state
        assert max(S.iso)<1e8*EPS
        S.gl=[grp(a,0) for a in S.A]; S.gr=[grp(a,1) for a in S.A]; S.nA=[{q:nf(v) for q,v in a.items()} for a in S.A]; S.dim=[{O0:1}]+[{r:v.shape[1] for (l,r),v in a.items()} for a in S.A]
        for k,a in enumerate(S.A): assert all(r in nxt(l) and v.shape==(S.dim[k][l],S.dim[k+1][r]) for (l,r),v in a.items())
        bar=lambda r: (N-r[0],r[1]); C={r:c.astype(DT) for r,c in C.items() if r in S.dim[n] and bar(r) in S.dim[n]}; sg=1. if sum(float(np.vdot(C[r],C[bar(r)].T)) for r in C)>0 else -1.
        C={r:(c+DT(sg)*C[bar(r)].T)/2 for r,c in C.items()}; x=DT(1/math.sqrt(math.fsum(float(np.vdot(c,c)) for c in C.values()))); S.C={r:c*x for r,c in C.items()}          # exactly (anti)symmetric
        t=[float(np.vdot(c,c)) for c in S.C.values()]; off=abs(math.fsum(t)-1)+sum(gam(c.size)*v for c,v in zip(S.C.values(),t))+4*EPS; S.off=off          # norm squared minus one
        S.R=[None]*(n+1); S.R[n]={O0:([()],{(r,r):(c@c.T)[:,None,:] for r,c in S.C.items()},np.array([sum(gam(c.shape[1])*nf(c)**2*math.sqrt(len(c)) for c in S.C.values())+2*off]),np.ones(1))}
        for k in range(n-1,-1,-1): S.R[k]=S.step(True,k,S.R[k+1],[-1])
        log('state: multiplets',[sum(d.values()) for d in S.dim],'distance to isometries %.1e'%max(S.iso),'trace minus one %.1e'%(S.R[0][O0][1][O0,O0][0,0,0]-1),'error of densities %.1e'%S.R[0][O0][2][0])
    def step(S,right,k,X,ops,keep=None):
        """One site further: every channel meets every operator of ops. keep(charge,rank): channels wanted"""
        A=S.A[k]; nA=S.nA[k]; nb,inv=(S.gr[k],S.gl[k]) if right else (S.gl[k],S.gr[k]); D=S.dim[k if right else k+1]; d=3*S.iso[k]; out={}; use={}; by={}; sg=1 if right else -1
        for t0,(lab,E,er,sz) in X.items():
            for b1,b in E:
                if b1 in nb: by.setdefault(b,[]).append((t0,b1))
            for a in ops:
                k2,q2,tab=SOP[a]; ket={s2:s1 for s1,s2 in tab}
                for K1 in range(abs(t0[1]-k2),t0[1]+k2+1,2):
                    t=(t0[0]-q2,K1) if right else (t0[0]+q2,K1)
                    if keep is None or keep(*t):
                        L,_,e,s=out.setdefault(t,([],{},[],[])); g=growth(a,t0[1],K1,right); use.setdefault(t0,[]).append((t,len(L),tab,ket)); L+=[x if a==-1 else ((a,t0[1]),)+x if right else x+((a,K1),) for x in lab]; e.append(g*(er*(1+d)+d*sz)*(1+1e-9)); s.append(g*sz)
        out={t:(L,N,np.concatenate(e),np.concatenate(s)) for t,(L,N,e,s) in out.items()}
        for c,bs in inv.items():
            acc={}; ae={}
            for b in bs:
                a2=A[(c,b) if right else (b,c)]; na=nA[(c,b) if right else (b,c)]; s2=sg*(b[0]-c[0])
                for t0,b1 in by.get(b,()):
                    m=X[t0][1][b1,b]; y=None
                    for t,o,tab,ket in use.get(t0,()):
                        if s2 not in ket: continue
                        s1=ket[s2]; e,co=tab[s1,s2]
                        for c1 in nb[b1]:
                            if sg*(b1[0]-c1[0])!=s1 or not abs(c1[1]-c[1])<=t[1]<=c1[1]+c[1]: continue
                            w=co*(weight(t,e,t0,s1,s2,(c1[1],c[1],b1[1],b[1])) if right else weight(t0,e,t,s1,s2,(b1[1],b[1],c1[1],c[1])))
                            if w==0: continue          # only by a selection rule
                            if y is None: y=(m.reshape(-1,m.shape[2])@(a2.T if right else a2)).reshape(m.shape[0],m.shape[1],-1); ny=norms(y); ey=gam(m.shape[2])*na*norms(m)
                            q=(t,o,b1,c1); z=DT(w)*y; ez=abs(w)*ey+WERR*ny
                            if q in acc: acc[q]+=z; ae[q]+=ez
                            else: acc[q]=z; ae[q]=ez
            for (t,o,b1,c1),z in acc.items():
                a1=A[(c1,b1) if right else (b1,c1)]; na=nA[(c1,b1) if right else (b1,c1)]; y=((a1 if right else a1.T)@z.reshape(len(z),-1)).reshape(-1,z.shape[1],z.shape[2]); L,N,err,_=out[t]
                if (c1,c) not in N: N[c1,c]=np.zeros((D[c1],len(L),D[c]),DT)
                N[c1,c][:,o:o+z.shape[1]]+=y; err[o:o+z.shape[1]]+=(gam(len(z))*na*norms(z)+na*ae[t,o,b1,c1])*(math.sqrt(min(D[c1],D[c])) if right else 1.)*(1+1e-9)
        return out
    def join(S,X,Y):
        """{path: (value, error)} from left and right objects on the same bond"""
        out={}
        for t in X:
            if t not in Y: continue
            (la,E,eX,sX),(lb,G,eY,sY)=X[t],Y[t]; v=np.zeros((len(la),len(lb)),DT); e=(t[1]+1)*(1+1e-9)*(np.outer(eX,sY+eY)+np.outer(sX,eY)); qs=[q for q in E if q in G]
            for q in qs: x,y=E[q].transpose(1,0,2).reshape(len(la),-1),G[q].transpose(1,0,2).reshape(len(lb),-1).T; v+=x@y; e+=gam(x.shape[1]+len(qs))*np.outer(norms(E[q]),norms(G[q]))
            for i,p in enumerate(la):
                for j,r in enumerate(lb): out[p+r]=(float(v[i,j]),float(e[i,j]))
        return out
    def ident(S,k): return {O0:([()],{(l,l):np.eye(m,dtype=DT)[:,None,:] for l,m in S.dim[k].items()},np.zeros(1),np.ones(1))}
    def stack(S,X,Z):
        """channels of X, then those of Z (both of one type)"""
        (t,(la,E,e,s)),(t2,(lb,G,g,h))=*X.items(),*Z.items(); assert t==t2; N={}
        for q in {*E,*G}: x=(E[q] if q in E else G[q]).shape; N[q]=np.concatenate([E[q] if q in E else np.zeros((x[0],len(la),x[2]),DT),G[q] if q in G else np.zeros((x[0],len(lb),x[2]),DT)],1)
        return {t:(la+lb,N,np.concatenate([e,g]),np.concatenate([s,h]))}
    def pick(S,X,i): t,(la,E,e,s)=next(iter(X.items())); return {t:(la[i],{q:np.ascontiguousarray(m[:,i]) for q,m in E.items()},e[i],s[i])}
    def rows(S):
        """energy (value, error) of rows one and two: repulsion, ring hops, and the hops between them"""
        n=S.n; tot=[]; err=0.; X=None
        def put(f,v): tot.append(f*v[0]); return abs(f)*v[1]
        for k in range(W,n):
            x=k-W; R=S.R[k+1]; err+=put(16.,S.join(S.ident(k),S.step(True,k,R,[2]))[(2,0),])          # U = 8, and two rows
            for i in ([x-1] if x else [])+([0] if x==W-1 and W>2 else []): err+=put(4.,S.join(S.step(False,k,S.pick(X,slice(i,i+1)),['D'],keep=lambda q,K: K==0),R)[('C',1),('D',0)])          # hop, its conjugate, two rows
            Z=S.step(False,k,S.ident(k),['C']); X=Z if X is None else S.stack(S.step(False,k,X,[-1]),Z)
        _,E,eX,_=X[CT]; bar=lambda r: (S.N-r[0],r[1])
        for (r1,r),m in E.items():          # c+ on site x of row one, c on its neighbour in row two, the mirror image of site W-1-x of row one
            q=(bar(r),bar(r1))
            if q not in E or r not in S.C or r1 not in S.C: continue
            y=(m.reshape(-1,m.shape[2])@S.C[r]).reshape(m.shape[0],-1); z=np.ascontiguousarray(E[q][:,::-1].transpose(1,0,2)); z=z.reshape(-1,z.shape[2]); g=y@z
            tot.append(2*(-1)**r[0]*mirror_sign(r1[1],r[1])*float(np.vdot(S.C[r1],g))); err+=2*(gam(m.shape[2])+gam(len(z))+gam(g.size)+WERR)*(1+1e-9)*nf(m)*nf(S.C[r])*nf(z)*nf(S.C[r1])          # |mirror_sign| <= 1
        return math.fsum(tot),(err+4*float(np.sum(eX+eX[::-1]+eX*eX[::-1]))+8*W*S.off)*(1+1e-9)+1e3*EPS
    def vertical(S):
        """{(c0,c0+1,W+x): values of (operators on c0, c0+1) x (annihilator on W+x)} for x = c0 and c0+1, c0 even"""
        out={}; Y=None
        for k in range(S.n-1,W-1,-1): Z=S.step(True,k,S.R[k+1],['D']); Y=Z if Y is None else S.stack(S.step(True,k,Y,[-1]),Z)          # channel i belongs to x = W-1-i
        for c0 in range(W-2,-1,-2):
            for i in (0,1): out[c0,c0+1,W+c0+1-i]=S.join(S.ident(c0),S.step(True,c0,S.step(True,c0+1,S.pick(Y,slice(i,i+1)),ALL),ALL,keep=lambda q,K: (q,K)==O0))
            if c0:
                Y=S.pick(Y,slice(2,None))
                for k in (c0+1,c0): Y=S.step(True,k,Y,[-1])
        return out
    def cluster(S,c):
        """values of all scalar operators on four sites of row zero"""
        key=c[:3]
        if key not in S.memo:
            X=S.step(False,c[0],S.ident(c[0]),ALL)
            for k in range(c[0]+1,c[1]): X=S.step(False,k,X,[-1])
            X=S.step(False,c[1],X,ALL)
            for k in range(c[1]+1,c[2]): X=S.step(False,k,X,[-1])
            S.memo[key]=X
        X=S.memo[key]; key=(None,*c[2:])
        if key not in S.memo:
            Y=S.step(True,c[3],S.R[c[3]+1],ALL)
            for k in range(c[3]-1,c[2],-1): Y=S.step(True,k,Y,[-1])
            S.memo[key]=S.step(True,c[2],Y,ALL)
        return S.join(X,S.memo[key])
