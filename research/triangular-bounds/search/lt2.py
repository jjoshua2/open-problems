# LTI lower bound: H(x)=sum_o x_o O_o, O_o orbit sums of pair (and 4-spin) operators, translation sums fixed.
import numpy as np, sys, time, itertools
import scipy.sparse as sp, scipy.sparse.linalg as sla
from lti_geo import cluster,dist,syms,cls
import os
J2=float(os.environ.get('J2','0'))
def canon_class(vs):  # class of a tuple-of-pairs operator modulo translation and C6v
    best=None
    for ref in(0,1):
        for r in range(6):
            q=[]
            for p in vs:
                g=[]
                for (x,y) in p:
                    if ref: x,y=y,x
                    for _ in range(r): x,y=-y,x+y
                    g.append((x,y))
                q.append(g)
            m=min(a for g in q for a in g)
            k=tuple(sorted(tuple(sorted((a[0]-m[0],a[1]-m[1]) for a in g)) for g in q))
            if best is None or k<best: best=k
    return best
class Cl:
    def __init__(S,P,rmax=99,four=0,verbose=False):
        S.P=P; n=S.n=len(P); G=syms(P); S.G=G
        # abelian subgroup of involutions
        inv=[g for g in G if all(g[g[i]]==i for i in range(n)) and g!=tuple(range(n))]
        gens=[]
        for g in inv:
            if all(tuple(g[h[i]] for i in range(n))==tuple(h[g[i]] for i in range(n)) for h in gens):
                span={tuple(range(n))}
                for h in gens: span|={tuple(h[a[i]] for i in range(n)) for a in span}
                if g not in span: gens.append(g)
        S.gens=gens
        pairs=list(itertools.combinations(range(n),2)); ops=[(p,) for p in pairs if dist((P[p[1]][0]-P[p[0]][0],P[p[1]][1]-P[p[0]][1]))<=rmax]
        if four:
            for q in itertools.combinations(range(n),4):
                d=[dist((P[b][0]-P[a][0],P[b][1]-P[a][1])) for a,b in itertools.combinations(q,2)]
                if max(d)<=four:
                    a,b,c,e=q; ops+=[((a,b),(c,e)),((a,c),(b,e)),((a,e),(b,c))]
        seen={}; orbs=[]
        for o in ops:
            if o in seen: continue
            O=set()
            for g in G: O.add(tuple(sorted(tuple(sorted((g[a],g[b]))) for a,b in o)))
            for q in O: seen[q]=len(orbs)
            orbs.append(sorted(O))
        cl=[canon_class([[P[i] for i in p] for p in o[0]]) for o in orbs]
        C=sorted(set(cl)); S.nn=canon_class([[(0,0),(1,0)]])
        # drop 4-spin classes with a single orbit (coefficient forced to zero)
        keep=[k for k in range(len(orbs)) if cl[k]==S.nn or cl.count(cl[k])>1]
        S.orbs=[orbs[k] for k in keep]; cl=[cl[k] for k in keep]; C=sorted(set(cl),key=str)
        S.no=len(S.orbs); S.size=np.array([len(o) for o in S.orbs],float)
        S.Aeq=np.array([[S.size[o] if cl[o]==c else 0 for o in range(S.no)] for c in C]); S.nnn=canon_class([[(0,0),(1,1)]]); S.beq=np.array([3. if c==S.nn else 3.*J2 if c==S.nnn else 0. for c in C])
        S.build(); 
        if verbose: print('n',n,'group',len(G),'gens',len(gens),'orbits',S.no,'free',S.no-len(C),'blocks',[B.shape[0] for B in S.eye],flush=True)
    def build(S):
        n=S.n; up=n//2
        st=np.array([sum(1<<i for i in c) for c in itertools.combinations(range(n),up)],np.int64); st.sort(); N=len(st); S.st=st
        def act(g): 
            r=np.zeros_like(st)
            for i in range(n): r|=((st>>i)&1)<<g[i]
            return np.searchsorted(st,r)
        T=[act(g) for g in S.gens]
        if n%2==0: T.append(np.searchsorted(st,((1<<n)-1)^st))
        S.T=T; I=sp.identity(N,format='csr')
        Q=[]
        for chi in itertools.product((1,-1),repeat=len(T)):
            # projector columns
            rep=np.arange(N); ph=np.ones(N); els=[(np.arange(N),1.)]
            for t,c in zip(T,chi): els+=[(t[e],s*c) for e,s in els]
            idx=np.array([e for e,_ in els]); sg=np.array([s for _,s in els])
            m=idx.min(0); isrep=m==np.arange(N); reps=np.nonzero(isrep)[0]
            rows=idx[:,reps].ravel(); cols=np.tile(np.arange(len(reps)),len(els)); v=np.repeat(sg,len(reps))
            q=sp.csc_matrix((v,(rows,cols)),shape=(N,len(reps))); nr=np.sqrt(np.asarray(q.multiply(q).sum(0)).ravel())
            ok=nr>1e-9; q=q[:,ok]@sp.diags(1/nr[ok]); 
            if q.shape[1]: Q.append(q.tocsr())
        S.Q=Q; S.eye=[sp.identity(q.shape[1]) for q in Q]
        cache={}
        def h(p):
            if p not in cache:
                i,j=p; d=((st>>i)^(st>>j))&1; t=np.where(d==1,st^((1<<i)|(1<<j)),st); k=np.searchsorted(st,t)
                cache[p]=sp.csr_matrix((np.full(N,.5),(k,np.arange(N))),shape=(N,N))-.25*I
            return cache[p]
        S.ops=[]
        for o in S.orbs:
            O=0
            for q in o:
                X=h(q[0])
                if len(q)==2: X=X@h(q[1])
                O=O+X
            S.ops.append([(q.T@O@q).tocsr() for q in Q])
def master(M0,MZ,tr,rel=2e-6,iters=30):
    nb=len(M0); nz=MZ[0].shape[0]; Ks=[len(m) for m in M0]; KT=sum(Ks)
    G=[np.concatenate([MZ[b],-np.eye(Ks[b])[None]]) for b in range(nb)]; y=np.zeros(nz+1); y[-1]=min(np.linalg.eigvalsh(m)[0] for m in M0)-.1; mu=.1
    def ok(y):
        if nz and np.abs(y[:-1]).max()>=tr: return None
        try: return [np.linalg.cholesky(M0[b]+np.tensordot(y,G[b],1)) for b in range(nb)]
        except np.linalg.LinAlgError: return None
    phi=lambda y,L: y[-1]+mu*(sum(2*np.log(np.diag(l)).sum() for l in L)+np.log(tr*tr-y[:-1]**2).sum())
    while True:
        for _ in range(iters):
            L=ok(y); g=np.zeros(nz+1); H=np.zeros((nz+1,nz+1))
            for b in range(nb):
                Li=np.linalg.inv(L[b]); B=Li@G[b]@Li.T; Bf=B.reshape(nz+1,-1); g+=mu*np.trace(B,axis1=1,axis2=2); H+=mu*Bf@Bf.T
            g[-1]+=1; yy=y[:-1]; d=tr*tr-yy**2
            g[:-1]-=mu*2*yy/d; H[np.arange(nz),np.arange(nz)]+=mu*(2/d+4*yy**2/d**2)
            s=np.linalg.solve(H,g); dec=g@s
            if dec<mu*1e-3: break
            a=1.; f0=phi(y,L)
            while a>1e-12:
                q=y+a*s; Lq=ok(q)
                if Lq is not None and phi(q,Lq)>=f0+.1*a*dec: y=q; break
                a*=.5
            else: break
        if mu*(KT+2*nz)<rel: break
        mu*=.15
    # dual weights: P_b ~ mu * inv(S_b)
    L=ok(y); W=[]
    for b in range(nb): Li=np.linalg.inv(L[b]); W.append(mu*Li.T@Li)
    y[-1]+=mu*(KT+2*nz); return y,W
def solve(C,iters=80,tol=2e-5,tr=.3,nev=2,tmax=60,verbose=False,x0=None):
    t0=time.time(); Aeq,beq=C.Aeq,C.beq; nc=len(beq)
    Z=np.linalg.svd(Aeq)[2][nc:].T; nz=Z.shape[1]
    x=np.zeros(C.no); k=[i for i in range(C.no) if Aeq[np.argmax(beq),i]>0]; x[k]=3/C.size[k].sum()
    if J2: k=[i for i in range(C.no) if Aeq[[j for j in range(nc) if abs(beq[j]-3*J2)<1e-12][0],i]>0]; x[k]=3*J2/C.size[k].sum()
    if x0 is not None: x=x0
    B=len(C.Q); V=[None]*B; M=[None]*B; best=-9; up=np.inf; atb=True; rng=np.random.default_rng(0)
    for it in range(iters):
        es=[];vs=[]
        for b in range(B):
            A=sum(x[o]*C.ops[o][b] for o in range(C.no) if x[o]!=0)
            if A.shape[0]<400: e,v=np.linalg.eigh(A.toarray()); e=e[:nev];v=v[:,:nev]
            else: 
                e,v=sla.eigsh(A,k=nev,which='SA',tol=1e-5,v0=rng.standard_normal(A.shape[0])); i=np.argsort(e);e=e[i];v=v[:,i]
            es.append(e);vs.append(v)
        lam=min(e[0] for e in es)
        if lam>best: 
            best=lam;xb=x.copy(); tr=min(tr*3,3.) if it>1 else tr
        else: tr*=.4
        if verbose: print(f'  it{it} lam={lam:.6f} best={best:.6f} up={up:.6f} tr={tr:.2g} K={[v.shape[1] if v is not None else 0 for v in V]} t={time.time()-t0:.0f}',flush=True)
        if up-best<tol and not atb: break
        if time.time()-t0>tmax: break
        for b in range(B):
            sel=es[b]<max(up if np.isfinite(up) else 9,lam+.15)+.05
            N=vs[b][:,sel]
            if V[b] is None: V[b]=np.zeros((len(vs[b]),0)); M[b]=np.zeros((C.no,0,0)); N=vs[b]
            N=N-V[b]@(V[b].T@N); u,r,_=np.linalg.svd(N,full_matrices=False); N=u[:,r>1e-4]
            if N.shape[1]==0: continue
            N=N-V[b]@(V[b].T@N); N=np.linalg.qr(N)[0]
            Vn=np.hstack([V[b],N]); k0=V[b].shape[1]; K=Vn.shape[1]; m=np.zeros((C.no,K,K)); m[:,:k0,:k0]=M[b]
            for o in range(C.no):
                r=Vn.T@(C.ops[o][b]@N); m[o][:,k0:]=r; m[o][k0:,:]=r.T
            V[b]=Vn;M[b]=m
        M0=[np.tensordot(xb,m,1) for m in M]; MZ=[np.tensordot(Z.T,m,1) for m in M]
        y,W=master(M0,MZ,tr); up=y[-1]; x=xb+Z@y[:nz]; atb=np.abs(y[:nz]).max()>.9*tr
        # drop directions with no weight
        for b in range(B):
            K=len(W[b])
            if K>30:
                w,u=np.linalg.eigh(W[b]); u=u[:,np.argsort(-w)[:22]]; V[b]=V[b]@u; M[b]=u.T@M[b]@u
    return best,up,xb,it
if __name__=='__main__':
    name=sys.argv[1]; rmax=int(sys.argv[2]); four=int(sys.argv[3]); tm=float(sys.argv[4])
    C=Cl(cluster(name),rmax,four,True); b,u,x,it=solve(C,tmax=tm,verbose=len(sys.argv)>5)
    print(f'RESULT {name} n={C.n} rmax={rmax} four={four} bound={b:.5f} up={u:.5f} it={it}',flush=True)
    np.savez(f'x_{name}_{rmax}_{four}{"_J"+str(J2) if J2 else ""}.npz',x=x)
