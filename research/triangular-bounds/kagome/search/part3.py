# ---------- stored operators: whole numbers for regions of the lattice ----------
def loewdin(Y,k=3):
    for _ in range(k): w,q=np.linalg.eigh(Y.T@Y); Y=Y@((q/np.sqrt(w))@q.T)
    return Y
def classes(sites,irreps,beta,seed):
    """For every spin and symmetry class of a region: eigenvectors of its Heisenberg model and the logarithms of the weights exp(-beta E)/Z.  The bonds are
    made slightly unequal: some of these clusters have equal levels otherwise, and then the vectors would depend on the machine."""
    rp=paths(len(sites)); rng=np.random.default_rng(seed); out={}; ix={p:i for i,p in enumerate(sites)}; ex=[]
    for x,y in sites:
        for a,b in NEIGHBOURS:
            if (x+a,y+b) in ix: o=list(range(len(sites))); i,j=ix[x,y],ix[x+a,y+b]; o[i],o[j]=j,i; ex.append(word(o))
    bond=.5+.03*rng.uniform(-1,1,len(ex))
    for S,n in rp.dim.items():
        I=np.eye(n); H=sum(b*rp.apply(w,S,I) for b,w in zip(bond,ex))
        for k,pr in enumerate(irreps):
            Pm=sum(co*rp.apply(moved(sites,f),S,I) for co,f in pr); d=int(round(np.trace(Pm))); om=rng.normal(size=(n,d))
            if d: Y=loewdin(Pm@om); h=Y.T@H@Y; e,v=np.linalg.eigh((h+h.T)/2); v=v*np.where(v.T@rng.normal(size=d)<0,-1.,1.); out[S,k]=(Y@v,e)
    e0=min(float(e[0]) for _,e in out.values()); Z=sum((S+1)*np.exp(-beta*(e-e0)).sum() for (S,k),(B,e) in out.items())
    return {k:(B,-beta*(e-e0)-math.log(Z)) for k,(B,e) in out.items()}
def weight(S,a,b):
    """Square root of (S+1) (p - q)/(ln p - ln q), a = ln p, b = ln q: how much a coefficient between two states counts."""
    d=abs(a[:,None]-b)/2; return ((S+1)*np.exp((a[:,None]+b)/2)*np.where(d<1e-4,1.,np.sinh(d)/np.where(d<1e-4,1.,d)))**.5
def plan(cl,odd):
    """Which numbers are stored, by decreasing weight: coefficients between the classes k and k+1, k even (even and odd under h), or within every class."""
    ref=[(S,k,m,t,np.ones(t.shape,bool) if odd else np.triu(np.ones(t.shape,bool))) for (S,k),(_,w) in cl.items() for m in [k+1 if odd else k] if (S,m) in cl and not (odd and k%2) for t in [weight(S,w,cl[S,m][1])]]
    return ref,np.argsort(-np.concatenate([t[i] for *_,t,i in ref]),kind='stable')
def unpack(sites,cl,odd,val):
    """Operator on the region from the stored numbers, which are weight x coefficient."""
    ref,o=plan(cl,odd); v=np.zeros(len(o)); v[o[:len(val)]]=val; a=0; X={S:np.zeros((n,n)) for S,n in paths(len(sites)).dim.items()}
    for S,k,m,t,i in ref:
        M=np.zeros(t.shape); n=int(i.sum()); M[i]=v[a:a+n]/t[i]; a+=n
        if not odd: M[np.diag_indices(len(M))]/=2
        x=cl[S,k][0]@M@cl[S,m][0].T; X[S]+=x+x.T
    return X
def parity(s,f): return [(.5,lambda p:p),(s*.5,f)]
def both_parities(f,g): return [[(x*y,(lambda p,a=a,b=b:a(b(p)))) for x,a in parity(s,f) for y,b in parity(t,g)] for s in (1,-1) for t in (1,-1)]
CLASSES=[[parity(1,OVERLAPS[0][1]),parity(-1,OVERLAPS[0][1])],both_parities(mirror,OVERLAPS[1][1])]          # X_0 on R_0, X_1 on R_1: odd under h_j, and X_1 even under the mirror
def numbers(s):
    b=np.frombuffer(lzma.decompress(base64.b85decode(s.replace('\n','')),format=lzma.FORMAT_RAW,filters=[dict(id=lzma.FILTER_LZMA2,lc=0,lp=0,pb=0,preset=9|lzma.PRESET_EXTREME)]),np.uint8).astype(int)
    z=b[:len(b)//2]+256*b[len(b)//2:]; return np.where(z&1,-((z+1)//2),z//2)
