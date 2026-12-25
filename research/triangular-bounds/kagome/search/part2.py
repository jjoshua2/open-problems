# ---------- the proof ----------
def on_cluster(R,X,S,error=None):
    """The blocks for total spin S of the operator X on the sites R, averaged over the mirror.  Adds a bound on the rounding error to error[S]."""
    C=paths(N); w=front(R)[::-1]+TURN; M=C.sum(len(R),X,S)
    if error is not None: error[S]+=17*len(w)*u*nf(M)
    M=C.both(w,S,M); return [M[np.ix_(k,k)] for k in SECTORS[S]]
def exponent(X,T):
    """-K/T without L in the blocks of C, and a bound on the error in norm.  K = average over the mirror of the bonds and of sum_j (X_j - h_j(X_j)): for ANY
    matrices X_j the average of K over all symmetries of the lattice is the Hamiltonian per site."""
    A={S:[np.zeros((len(k),)*2) for k in SECTORS[S]] for S in paths(N).dim}; err={S:1e-14 for S in A}
    for j,((R,h),x) in enumerate(zip(OVERLAPS,X)):
        rp=paths(len(R)); w=moved(R,h); Y={}; e=0.
        for S,n in rp.dim.items():
            a=(x[S]+x[S].T)/2; e=max(e,(gam(4)+18*len(w)*u)*2*nf(a)/T); a=a-rp.both(w,S,a)
            if j==0:
                I=np.eye(n)
                for p,q,wt in bonds(): o=list(range(len(R))); i,k=R.index(p),R.index(q); o[i],o[k]=k,i; a+=float(wt)*(.5*rp.apply(word(o),S,I)-.25*I)
                e=max(e,30*(8*2*len(R)+4)*u*n**.5/T)          # 24 bonds, weights adding up to 2, exchanges of at most 2 len(R) steps
            Y[S]=-(a+a.T)/(2*T); e=max(e,gam(4)*nf(Y[S]))
        for S in A:
            err[S]+=e
            for z,x in zip(A[S],on_cluster(R,Y,S,err)): z+=x
    A={S:[(a+a.T)/2 for a in b] for S,b in A.items()}; return A,{S:err[S]+4*u*max(map(nf,A[S])) for S in A}
def polar_gap(V,m=64):
    """Bound on |V - V'|_F, V' the matrix with orthonormal columns nearest to V.  V^T V is summed over chunks of rows to keep the rounding bound small."""
    n=len(V); g=np.zeros((V.shape[1],)*2)
    for i in range(0,n,m): x=V[i:i+m]; g+=x.T@x
    g[np.arange(len(g)),np.arange(len(g))]-=1; return 1.01*(nf(g)+gam(m+n//m+3)*nf(V)**2)
def eigen(A):
    """A = V' diag(w) V'^T + E, V' orthogonal: w, V, bound on |E|_F, bound on |V-V'|_F."""
    w,V=np.linalg.eigh(A); n=len(w); o=polar_gap(V); Y=V*w; return w,V,nf(A-Y@V.T)+gam(n+4)*nf(Y)*nf(V)*1.01+2*u*nf(A)+2.1*o*float(abs(w).max()),o
def cholesky_ok(A):
    """In-place Cholesky of the symmetric A, ordinary arithmetic only.  True if it runs to completion."""
    n=len(A); nb=96
    for j in range(0,n,nb):
        e=min(n,j+nb)
        if j: A[j:,j:e]-=A[j:,:j]@A[j:e,:j].T
        for k in range(j,e):
            if k>j: A[k:,k]-=A[k:,j:k]@A[k,j:k]
            d=A[k,k]
            if not d>0: return False
            A[k:,k]/=np.sqrt(d)
    return True
def largest(Y):
    """Rigorous upper bound on the largest eigenvalue of the symmetric Y (Cholesky with Rump's error bound)."""
    n=len(Y); x=np.random.default_rng(1).normal(size=n); V=[]; al=[]; be=[0.]
    for k in range(min(n,60)):          # Lanczos: only a guess
        x=x-sum((v*(v@x) for v in V),np.zeros(n)); x=x-sum((v*(v@x) for v in V),np.zeros(n)); b=np.linalg.norm(x)
        if b<1e-12*(1+nf(Y)): break
        be.append(b); x=x/b; V.append(x); x=Y@x; al.append(V[-1]@x)
    m=len(al); t=np.diag(al)+np.diag(be[2:m+1],1)+np.diag(be[2:m+1],-1); guess=float(np.linalg.eigvalsh(t)[-1]); step=1e-7*abs(guess)+1e-300
    while True:
        t=guess+step; M=-Y; i=np.arange(n); M[i,i]+=t; tr=float(np.trace(M)); g=gam(n+4)
        if cholesky_ok(M): return t+(g/(1-g)*tr+4*u*(abs(t)+float(abs(Y[i,i]).max())))*1.01
        step*=4
def certify(A0,err0,T,w,V,cut=1e-15):
    """Rigorous floor from L = V' diag(w) V'^T (w, V: dictionaries over the spins of B)."""
    o={q:polar_gap(V[q]) for q in V}; L={}; el=0.
    for q in V: Y=V[q]*w[q]; L[q]=Y@V[q].T; L[q]=(L[q]+L[q].T)/2; el=max(el,gam(len(Y)+4)*nf(Y)*nf(V[q])*1.01+2.1*o[q]*float(abs(w[q]).max()))
    A={S:[a.copy() for a in b] for S,b in A0.items()}; eL=lift(L,A); del L; delta=0.; E={}
    for S in list(A): E[S]=[]; b=A.pop(S); E[S]=[eigen((a+a.T)/2) for a in b]; delta=max(delta,err0[S]+el+eL[S]+max(e[2]+4*u*nf(a) for e,a in zip(E[S],b)))
    top=max(float(x[0][-1]) for b in E.values() for x in b); G={}; eps=0.
    for S in list(E):
        G[S]=[]; t=0.
        for x,W,_,oo in E.pop(S):
            j=int(np.searchsorted(x,top+math.log(cut))); f=W[:,j:]*np.exp((x[j:]-top)/2); fr=nf(f); G[S].append(f@f.T); t=max(t,2.01*oo+oo*oo+(gam(len(x)+8)+16*u)*fr*fr*1.01+(cut if j else 0.))
        eps=max(eps,t+17*u*math.hypot(*map(nf,G[S])))
    R=trace_c(G); del G; eps=2.0001*eps+16*u*max(nf(x) for x in R.values()); lam=0.; tops={}
    for q,r in R.items():
        l=w[q]; n=len(l); x=V[q].T@(r@V[q]); e=eps+2.1*o[q]*nf(r)+2.1*gam(n)*nf(V[q])*nf(r); d=abs(l[:,None]-l[None])/2; k=np.where(d<1e-4,1-d*d/6,d/np.sinh(np.where(d<1e-4,1.,d)))*np.exp(-(l[:,None]+l[None])/2)
        y=x*k; y=(y+y.T)/2; i=np.arange(n); y[i,i]+=e*np.exp(-l)*(1+1e-12)+1e-11*nf(y); tops[q]=largest(y); lam=max(lam,tops[q])
    v=-T*(math.log(lam)+top+delta); say('floor',v,' error in the exponent %.1e, after it %.1e'%(delta,eps),' ln of the largest eigenvalue per spin',{q:round(math.log(x)+top,5) for q,x in tops.items()}); return v-1e-12

# ---------- search for a good L (nothing here is trusted) ----------
def density(A,cut):
    """tr_c exp(A) / trace, with its eigenvectors: spin -> (eigenvalues, vectors); and ln trace."""
    E={S:[np.linalg.eigh((a+a.T)/2) for a in b] for S,b in A.items()}; top=max(float(w[-1]) for b in E.values() for w,_ in b); z=top+math.log(sum((S+1)*np.exp(w.astype(float)-top).sum() for S,b in E.items() for w,_ in b)); G={}
    for S,b in E.items():
        G[S]=[]
        for w,V in b: j=int(np.searchsorted(w,top+math.log(cut))); f=V[:,j:]*np.exp((w[j:].astype(float)-z)/2).astype(V.dtype); G[S].append(f@f.T)
    return {q:np.linalg.eigh(x) for q,x in trace_c(G).items()},z
def log_of(ev,clip):
    c=clip*max(float(w[-1]) for w,_ in ev.values()); return {q:np.log(np.maximum(w.astype(float),c)) for q,(w,_) in ev.items()}
def improve(A0,T,L,steps,dt,start=None,clip=1e-6):
    """L <- L + step (ln tr_c exp(-K/T + average of L) - L) + momentum (L - last L): large steps for the slow directions (operators on the inner sites).  start: the
    blocks of a first guess of the whole exponent, in place of L."""
    A0={S:[a.astype(dt) for a in b] for S,b in A0.items()}; last=None
    if start: ev,z=density({S:[a.astype(dt) for a in b] for S,b in start.items()},1e-9); ln=log_of(ev,clip); L={q:(V*ln[q].astype(dt))@V.T for q,(_,V) in ev.items()}; say('start, value %.6f'%(-T*z))
    L={q:x.astype(dt) for q,x in L.items()}
    for k,(step,momentum) in enumerate(steps):
        A={S:[a.copy() for a in b] for S,b in A0.items()}; lift(L,A,dt); ev,z=density(A,1e-9 if dt==f32 else 1e-13); ln=log_of(ev,clip); new={q:(V*ln[q].astype(dt))@V.T-L[q] for q,(_,V) in ev.items()}; ch=max(float(abs(x).max()) for x in new.values())
        L,last={q:L[q]+dt(step)*new[q]+(dt(momentum)*(L[q]-last[q]) if last and momentum else 0) for q in L},L; say('round',k+1,dt.__name__,'value %.6f'%(-T*z),'change %.4f'%ch)
    return L
