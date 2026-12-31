"""Relaxations with extra conditions, for the trials."""
import os
for _n in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"): os.environ[_n]="1"
import pickle, itertools
from fractions import Fraction
import numpy as np, relax
from relax import Block, cluster_operators, stationary, canonical, Relaxation
EXACT6={"1/2":-0.503810}

def problem(L,J2,log=print,triples=5,quads=2,local=2,odd=9,fives=5,gspairs=None,make=None,extra=None,**kw):
    lat=relax.square(L); cp=(Fraction(1),Fraction(J2)); d=lat.distances(); far=d.max()
    ops=lambda *a: cluster_operators(lat,d,*a)
    gp=local if gspairs is None else (far if gspairs=="all" else gspairs)
    more=(extra(lat,d) if extra else {})     # block index -> extra operators
    g=[more.get(i,[]) for i in range(6)]
    blocks=[Block(lat,ops(far,triples,(0,1,2,10),quads)+g[0]),Block(lat,ops(far,triples,(3,4,5,9),quads)+g[1]),
            Block(lat,ops(far,triples if kw.get("t7far") else local,(6,7,11),quads)+g[2]),
            Block(lat,ops(gp,local,(0,1,2))+g[3],1),Block(lat,ops(gp,local,(4,5))+g[4],1),Block(lat,ops(gp,kw.get("gs7",0),(6,7))+g[5],1)]
    if kw.get("spin3"):
        blocks.append(Block(lat,[(12,s) for t,s in ops(0,kw["spin3"],(5,)) if t==5],0))
    if kw.get("gs3"):
        blocks.append(Block(lat,[(12,s) for t,s in ops(0,kw["gs3"],(5,)) if t==5],1))
    P=Relaxation(lat,cp,blocks,stationary(lat,d,odd,fives),log)
    P.J2=Fraction(J2)
    if make: make(P)
    return P

def full(P,flatview):
    return [[np.asarray(W@(W.conj()@x.T).T) for W,x in zip(b.real,Xb)] for b,Xb in zip(P.blocks,flatview)]
def save(path,P,S):
    pickle.dump(dict(y=S.y,keys=P.keys,ops=[b.ops for b in P.blocks],scale=[b.scale for b in P.blocks],
        s=[[x.copy() for x in b] for b in S.view(S.s)],u=[[x.copy() for x in b] for b in S.view(S.u)],rho=S.rho,nu=S.nu),open(path,"wb"))
def embed(P,S,old,rho):
    out=[]; cst=S.const
    for i,b in enumerate(P.blocks):
        if i>=len(old["ops"]): out+=[c.copy() for c in cst[i]]; continue
        oo=old["ops"][i]; pos=[j for j,o in enumerate(oo) if o in b.ops]; new=[b.ops.index(oo[j]) for j in pos]
        ob=Block.__new__(Block); ob.lat,ob.kind=P.lat,b.kind
        Block.__init__(ob,P.lat,oo,b.kind); ob.momenta()
        r=(b.scale[new]/old["scale"][i][pos])
        for k,W in enumerate(b.real):
            z=np.zeros((b.n,b.n),complex)
            for m,f,rr in ((old["s"][i][k],1,r),(old["u"][i][k],old["rho"]/rho,1/r)):
                Wo=ob.real[k]; x=np.asarray(Wo.conj()@(Wo@m).T).T    # to the operator basis
                z[np.ix_(new,new)]+=f*x[np.ix_(pos,pos)]*rr[:,None]*rr if not np.isscalar(rr) else 0
            q=np.asarray(W.T@(W.conj().T@z).T).T.real
            miss=[j for j in range(b.n) if j not in set(new)]
            out.append((q+q.T)/2)
    return S.flat([out])

class Forms:
    """Linear forms in the moments: sums of products of two operators."""
    def __init__(self,P): self.P,self.N=P,P.lat.n
    def products(self,terms,kind=0):
        """terms: (row, coefficient, (type, sites), (type, sites)); returns sparse (row,key,val)."""
        pad=lambda s: tuple(int(x) for x in s)+(0,)*(5-len(s))
        r,k,v=self.P.expand([t[2][0] for t in terms],[pad(t[2][1]) for t in terms],[t[3][0] for t in terms],[pad(t[3][1]) for t in terms],kind)
        rows=np.array([t[0] for t in terms]); c=np.array([float(t[1]) for t in terms])
        return rows[r],k,v*c[r]
    def matrix(self,terms,nrows,kind=0):
        """Rows whose moments are all known, as a sparse matrix on P.keys; and which rows these are."""
        import scipy.sparse as sp
        r,k,v=self.products(terms,kind)
        known=np.isin(k,self.P.keys); bad=np.unique(r[~known]); keep=~np.isin(r,bad)
        M=sp.csr_matrix((v[keep],(r[keep],np.searchsorted(self.P.keys,k[keep]))),shape=(nrows,len(self.P.keys)))
        M.sum_duplicates()
        good=np.setdiff1d(np.arange(nrows),bad)
        return M,good

def orbits(lat,t,sites):
    seen=[]; have=set()
    for s in sites:
        q=min(canonical(t,g[list(s)])[0] for g in lat.group)
        if q not in have: have.add(q); seen.append(q)
    return seen

def pair_orbits(lat): return orbits(lat,4,[(0,b) for b in range(1,lat.n)])

def quad_orbits(lat,d,r):
    out=[]
    near=[b for b in range(1,lat.n) if d[0,b]<=r]
    for rest in itertools.combinations(near,3):
        if all(d[x,y]<=r for x,y in itertools.combinations(rest,2)):
            s=(0,)+rest
            for q in ((s[0],s[1],s[2],s[3]),(s[0],s[2],s[1],s[3]),(s[0],s[3],s[1],s[2])): out.append(q)
    return orbits(lat,9,out)

def spin_zero_rows(P,quads=2):
    """<(S_tot . S_a) X> = 0 for X = 1, D_bc, D_bc D_de; 4-, 6-spin parts."""
    lat=P.lat; N=lat.n; d=lat.distances(); terms=[]; r=0; names=[]
    for s in range(1,N): terms.append((0,1,(4,(0,s)),(3,())))
    terms.append((0,3,(3,()),(3,()))); names.append("1"); r=1
    seen=set()
    for b,c in itertools.combinations(range(1,N),2):
        q=min(canonical(2,g[[0,b,c]])[0] for g in lat.group)
        if q in seen: continue
        seen.add(q); a,b,c=q
        for s in range(N):
            terms.append((r,1,(4,(a,s)),(4,(b,c))) if s!=a else (r,3,(3,()),(4,(b,c))))
        names.append(q); r+=1
    for q in quad_orbits(lat,d,quads):
        qs={}
        for a in range(N):
            if a in q: continue
            # orbit representatives of (a,q)
            key=min((canonical(9,g[list(q)])[0],int(g[a])) for g in lat.group)
            if key in qs: continue
            qs[key]=1
            for s in range(N): terms.append((r,1,(4,(a,s)),(9,q)) if s!=a else (r,3,(3,()),(9,q)))
            names.append((a,q)); r+=1
    return terms,r,names

def energy_rows(P,quads=2,E=None):
    """<H X> - N E <X> (sigma convention H/N in S.S units) for X = 1, pairs, quads."""
    lat=P.lat; N=lat.n; d=lat.distances(); terms=[]; r=0; names=[]
    X=[(3,())]+[(4,q) for q in pair_orbits(lat)]+[(9,q) for q in quad_orbits(lat,d,quads)]
    for x in X:
        for a,b,j in P.int_bonds: terms.append((r,0.25*j/P.unit/N,(4,(a,b)),x))
        if E is not None: terms.append((r,-E,(3,()),x))
        names.append(x); r+=1
    return terms,r,names

def cluster(lat,d,n,r,keep=None):
    """Classes of n sites (containing site 0) with every distance at most r; keep: test on the distance list."""
    out=set(); near=[b for b in range(1,lat.n) if d[0,b]<=r]
    for rest in itertools.combinations(near,n-1):
        s=(0,)+rest
        ds=sorted(d[x,y] for x,y in itertools.combinations(s,2))
        if (not ds or ds[-1]<=r) and (keep is None or keep(ds)):
            out.add(min(tuple(sorted(int(t[x]) for x in s)) for t in lat.trans))
    return sorted(out)

def expand_ops(t,s):
    """All operators of one type on a set of sites."""
    if t in (0,): return [(0,s)]
    if t in (1,4,6,5,12): return [(t,s)]
    if t==2: return [(2,(s[i],)+tuple(x for x in s if x!=s[i])) for i in range(3)]
    if t==7: return [(7,s),(7,(s[1],s[2],s[0])),(7,(s[2],s[0],s[1]))]
    if t in (9,10,11): return [(t,(s[i],s[j])+tuple(s[k] for k in range(4) if k not in (i,j))) for i,j in itertools.combinations(range(4),2)]

def custom(L,J2,spec,odd=9,fives=5,log=print,after=None,sym=True,**kw):
    """spec: list of (kind, [(type, range or (range, keep))...]); type 3 is the identity."""
    lat=relax.square(L); cp=(Fraction(1),Fraction(J2)); d=lat.distances(); blocks=[]
    size={0:1,1:2,4:2,6:2,2:3,5:3,7:3,12:3,9:4,10:4,11:4}
    for kind,items in spec:
        ops=[]
        for t,r in items:
            if t==3: ops.append((3,())); continue
            r,keep,opkeep=(tuple(r)+(None,None))[:3] if isinstance(r,tuple) else (r,None,None)
            for s in cluster(lat,d,size[t],r,keep): ops+=[o for o in expand_ops(t,s) if opkeep is None or opkeep(d,o[1])]
        blocks.append(Block(lat,ops,kind))
    P=Relaxation(lat,cp,blocks,stationary(lat,d,odd,fives),log); P.J2=Fraction(J2)
    if after: after(P)
    return P
A=99; FAR=99
def base(t=5,q=2): return [(0,[(0,0),(1,99),(2,t),(10,q)]),(0,[(3,0),(4,99),(5,t),(9,q)]),(0,[(6,99),(7,2),(11,q)])]
def E0(p=2,t=2,q=0): return [(1,[(4,p),(5,t)]+([(9,q)] if q else []))]
from scipy.linalg import lapack, solve_triangular
import scipy.sparse as sp, scipy.sparse.csgraph
def reduce(P,log=print,spins=8):
    """Moments that occur only in ground-state blocks and equalities, and all moments of eight spins, are replaced
    by a basis of the different combinations that occur in the blocks. Works component by component.

    Same feasible Z and multipliers as before; the old problem is kept in P.big for the proof."""
    m=len(P.keys); seen=np.zeros(m,bool); seen[0]=True
    used=[]
    for b,A in zip(P.blocks,P.A):
        c=np.bincount(b.gather.ravel(),minlength=A.shape[0]); used.append(c>0)
        if b.kind==0: seen[np.unique(A[c>0].indices)]=True
    seen|=P.c!=0
    seen&=(P.keys&np.uint64(2**63-1))<(np.uint64(1)<<np.uint64(18*(spins//2-1)))    # moments of `spins` or more are always combined
    P.combine=None
    if seen.all(): P.big=None; return P
    # rows that gather never uses are dropped
    parts=[sp.diags(u.astype(float))@A[:,~seen] for u,A in zip(used,P.A)]+[P.B[:,~seen]]
    R=sp.vstack(parts).tocsr(); del parts; R.sum_duplicates(); R.eliminate_zeros()
    probe=R@np.random.default_rng(1).normal(size=R.shape[1]); probe2=R@np.random.default_rng(2).normal(size=R.shape[1])
    live=np.diff(R.indptr)>0
    ratio=np.where(live,probe2/np.where(live,probe,1),np.inf)
    probe3=R@np.random.default_rng(3).normal(size=R.shape[1]); other=np.where(live,probe3/np.where(live,probe,1),np.inf)
    _,first,inv=np.unique(np.stack([np.round(ratio,7),np.round(other,7)],1),axis=0,return_index=True,return_inverse=True); inv=inv.ravel()
    fac=np.where(live,probe/np.where(live,probe[first][inv],1),0)
    lift=np.full(len(first),-1); good=live[first]; lift[good]=np.arange(good.sum())
    U=R[first[good]]; size=np.sqrt(np.asarray(U.multiply(U).sum(1)).ravel()); U=(sp.diags(1/size)@U).tocsr(); n=U.shape[0]
    G=(U@U.T).tocsr()
    ncomp,label=sp.csgraph.connected_components(G,directed=False)
    order=np.argsort(label,kind="stable"); cut=np.concatenate([[0],np.cumsum(np.bincount(label,minlength=ncomp))])
    ri,ci,vi,basis=[],[],[],[]
    G=G[order][:,order]
    for q in range(ncomp):
        a,b=cut[q],cut[q+1]; idx=order[a:b]
        if b-a==1: ri.append(idx); ci.append([len(basis)]); vi.append([1.0]); basis.append(idx[0]); continue
        g=G[a:b,a:b].toarray()
        c,piv,rank,_=lapack.dpstrf(g,lower=1,tol=1e-9); piv=piv-1; L=np.tril(c)
        K=np.zeros((b-a,rank)); K[piv[:rank],np.arange(rank)]=1
        if rank<b-a:
            F=L[:rank,:rank]; back=lambda q: solve_triangular(F,solve_triangular(F,q.T,lower=True),lower=True,trans=1).T
            K[piv[rank:]]=solve_triangular(F,L[rank:,:rank].T,lower=True,trans=1).T
            Ub=U[idx[piv[:rank]]]; Ur=U[idx[piv[rank:]]]
            for _ in range(2): K[piv[rank:]]+=back(np.asarray(((Ur-sp.csr_matrix(K[piv[rank:]])@Ub)@Ub.T).todense()))
        K[abs(K)<1e-12]=0; x,y=np.nonzero(K)
        ri.append(idx[x]); ci.append(y+len(basis)); vi.append(K[x,y]); basis+=list(idx[piv[:rank]])
    rank=len(basis)
    X=sp.csr_matrix((np.concatenate(vi),(np.concatenate(ri),np.concatenate(ci))),shape=(n,rank))
    miss=abs(X@U[basis]-U); miss=miss.max() if miss.nnz else 0
    assert miss<1e-7,miss
    ok=np.nonzero(lift[inv]>=0)[0]
    E=sp.csr_matrix((fac[ok],(ok,lift[inv][ok])),shape=(R.shape[0],n))
    New=(E@sp.diags(size)@X).tocsr()
    err=abs(New@U[basis]-R); err=err.max() if err.nnz else 0; assert err<1e-5,err
    P.big=dict(keys=P.keys,A=P.A,B=P.B,c=P.c,most=P.most)
    at=0; A2=[]
    # each basis form is taken with its known part, so that its entry becomes a variable of its own (keeps the factor sparse)
    Rseen=sp.vstack([sp.diags(u.astype(float))@A[:,seen] for u,A in zip(used,P.A)]+[P.B[:,seen]]).tocsr()
    Sb=(sp.diags(1/size[basis])@Rseen[first[good][basis]]).tocsr()
    Rseen=(Rseen-New@Sb).tocsr(); Rseen.data[abs(Rseen.data)<1e-10]=0; Rseen.eliminate_zeros()
    most=np.asarray(abs(U[basis])@P.most[~seen]).ravel()+np.asarray(abs(Sb)@P.most[seen]).ravel()
    for A in P.A:
        A2.append(sp.hstack([Rseen[at:at+A.shape[0]],New[at:at+A.shape[0]]]).tocsr()); at+=A.shape[0]
    P.B=sp.hstack([Rseen[at:],New[at:]]).tocsr()
    P.A=A2; P.c=np.concatenate([P.c[seen],np.zeros(rank)]); P.most=np.concatenate([P.most[seen],most]); P.keys=np.concatenate([P.keys[seen],np.zeros(rank,np.uint64)])
    # a variable that occurs only in equalities is free: keep the combinations of equalities without it
    touched=np.zeros(len(P.keys),bool); touched[0]=True
    for A in P.A: touched[np.unique(A.indices)]=True
    P.combine=None
    if P.B.shape[0] and not touched.all():
        F=P.B[:,~touched].toarray(); size=np.maximum(np.linalg.norm(F,axis=1),1e-300); rows=np.linalg.norm(F,axis=1)>1e-9
        u_,s_,_=np.linalg.svd(F[rows]/size[rows,None]); r_=(s_>1e-9).sum()
        C=np.zeros((P.B.shape[0]-r_,P.B.shape[0])); n0=(~rows).sum(); C[np.arange(n0),np.nonzero(~rows)[0]]=1
        C[n0:,rows]=u_[:,r_:].T/size[rows]
        P.combine=C; B=C@P.B[:,touched].toarray(); B[abs(B)<1e-11]=0
        good=np.linalg.norm(B,axis=1)>1e-9; P.combine=C[good]
        P.B=sp.csr_matrix(B[good]); P.A=[A[:,touched] for A in P.A]; P.c=P.c[touched]; P.most=P.most[touched]; P.keys=P.keys[touched]
        log("equalities",len(C),"kept",good.sum())
    log("reduced",m,"moments to",len(P.keys),"with",rank,"forms of",n,"different; largest component",np.diff(cut).max())
    return P
def restore(P):
    for k,v in P.big.items(): setattr(P,k,v)
    return P
def has(*shapes):
    """Range rule: only sets with these sorted squared distances."""
    shapes=[tuple(x) for x in shapes]; return (max(x[-1] for x in shapes),lambda d:tuple(int(round(x)) for x in d) in shapes)
SQ=(1,1,1,1,2,2); L4=(1,1,1,2,4,5); T4=(1,1,1,2,2,4); Z4=(1,1,1,2,2,5); PAR=(1,1,4,4,5,5); SHIFT=(1,1,2,2,5,5); DIA=(2,2,2,2,4,4); BENT=(1,1,2,2,4,5)
def nn(r): return (r,lambda d:d[0]==1)
def mk(t=nn(5),q1=2,chi=2,q0=2,two=((6,99),),e=((4,99),(5,2))):
    return dict(spec=[(0,[(0,0),(1,99),(2,t),(10,q1)]),(0,[(3,0),(4,99)]+([(5,chi)] if chi else [])+[(9,q0)]),(0,list(two)),(1,list(e))])
def with_energy(E,quads=0):
    """Adds <H X> = N E <X> for X = D_ab: true if E is the ground energy per site."""
    def after(P):
        t,r,n=energy_rows(P,quads,E=E); M,g=Forms(P).matrix(t,r); g=[i for i in g if n[i]!=(3,())]
        P.B=sp.vstack([P.B,M[g]]).tocsr()
    return after

def bond3(d2,far): return (far,None,lambda d,s: d[s[1],s[2]]<=d2)          # S_a D_bc with bc a short bond
def bond4(d2,far,cross=99): return (far,None,lambda d,s: d[s[0],s[1]]<=d2 and d[s[2],s[3]]<=d2)   # products of two short bonds
