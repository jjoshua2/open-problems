"""kagome strips joined by one ten-spin gate per two bow ties (one hexagon of the seam)"""
import sys; sys.path.insert(0,'/home/user/kag'); sys.path.insert(1,'/home/user/ss'); _a=sys.argv; sys.argv=['x','4','96','1','o']
import su2k; from su2k import *; sys.argv=['x']; import mfloop; sys.argv=_a
import meanfield as mf, cert, os, time, copy
if os.path.exists('w.pkl'):
    _w=pickle.load(open('w.pkl','rb')); _w0=cert.weight
    def _wt(*a):
        if a not in _w: _w[a]=_w0(*a); _wt.new=1
        return _w[a]
    _wt.new=0; cert.weight=_wt
if os.path.exists('ops.pkl'): mf._ops.update(pickle.load(open('ops.pkl','rb')))
def savecache():
    if not os.path.exists('w.pkl') or cert.weight.new or not os.path.exists('ops.pkl'): pickle.dump(_w,open('w.pkl','wb')); pickle.dump(mf._ops,open('ops.pkl','wb'))
def total_spin(n):
    B={0:np.ones((1,1,1))}
    for k in range(n):
        C={}
        for j,v in B.items():
            for J in (j-1,j+1):
                if J>=0: C.setdefault(J,[]).append(np.einsum('axm,msM->axsM',v,su2.cg(j,1,J)).reshape(len(v),-1,J+1))
        B={J:np.concatenate(l) for J,l in C.items()}
    return [(J,torch.tensor(v.transpose(2,1,0).copy())) for J,v in sorted(B.items())]
def supop(X,n1,n2):
    n=n1+n2; b=X.shape[:-2]; k=len(b); X=X.reshape(*b,*[2]*(2*n)); p=[k+v for i in range(n) for v in (i,n+i)]; return X.permute(*range(k),*p).reshape(*b,4**n1,4**n2)
def zdiag(n,k): return torch.tensor([.5-((i>>(n-1-k))&1) for i in range(2**n)],dtype=T64)
TR_=torch.tensor([1.,0,0,1.],dtype=T64); SZ4=torch.tensor([.5,0,0,-.5],dtype=T64)
class Seam:
    def __init__(S,H=4,o=0):
        lat=S.lat=Kagome(H); n=S.n=lat.n; S.H=H; low,up=[],[]
        for x in (o,o+1):
            low+=[(x,H-1,0),(x,H-1,1)]; up+=[(x,H,0),(x-1,H,1)]; (low if x%2 else up).append((x,H-1,2))
        key=lambda s: lat.where(s)[1]; low.sort(key=key); up.sort(key=key); assert len(low)==len(up)==5
        S.sites=low+up; S.N=10; blk={}
        for b in (-1,0,1):
            for i,s in enumerate(S.sites): blk[lat.shift(s,b)]=(b,i)
        S.inb=[]; S.cross=[]; S.inner=[]; S.plain={}; Hm=torch.zeros(1024,1024,dtype=T64); cnt=0
        for a,b in lat.bonds():
            for t in (0,H):
                hit=False
                for q in (0,1,-1):
                    u,v=[(s[0]+2*q,s[1]+t,s[2]) for s in (a,b)]
                    if u in blk and blk[u][0]==0: hit=True; break
                    if v in blk and blk[v][0]==0: u,v=v,u; hit=True; break
                if hit: break
            if not hit:
                (k1,p1),(k2,p2)=lat.where(a),lat.where(b); assert k1==k2; p,q=sorted((p1,p2)); m=p//n*n; S.plain[p-m,q-m]=1.; continue
            i=blk[u][1]
            if v in blk:
                bv,j=blk[v]
                if bv==0: S.inb.append((i,j))
                else: S.cross.append((i,j,bv))
            else: S.inner.append((i,v))
        assert len(S.inb)+len(S.cross)+len(S.inner)+len(S.plain)==12*H
        S.h=torch.tensor(sum(su2.dots(10,[p]) for p in S.inb))
        P=lambda ss: [lat.where(s)[1] for s in ss]; lo=P(low); u_=P(up); S.keys={'l':lo+[p+n for p in lo],'u':u_+[p+n for p in u_]}
        # a strip's top edge is strip 0, its bottom edge strip 1: positions are per strip
        for i,v in S.inner: S.keys['i',i,v]=(lo if i<5 else u_)+P([v])
        def norm(v): m=(min(v)//n)*n; return [p-m for p in v]
        S.keys={k:norm(v) for k,v in S.keys.items()}; S.sorted={k:tuple(sorted(v)) for k,v in S.keys.items()}; S.perm={k:[S.sorted[k].index(p) for p in v] for k,v in S.keys.items()}
    def values(S,AL,dt=np.float32):
        P=mf.Paths(AL,dt); E={}; S.ops={}
        for q,key in S.sorted.items():
            v,pL,pR=P.values(key); E[q]={h:torch.tensor(np.asarray(x,np.float64)) for h,x in v.items()}; S.ops[q]=mf.operators(pL,pR,len(key)//2,len(key)-len(key)//2)
        S.pl=0.
        for (p,q) in S.plain: v,pL,pR=P.values((p,q)); X=mf.density({h:torch.tensor(np.asarray(x,np.float64)) for h,x in v.items()},mf.operators(pL,pR,1,1),2); S.pl+=float((X*SS.reshape(4,4)).sum())
        return E
    def dens(S,E):
        O={}
        for q in S.keys:
            X=mf.density(E[q],S.ops[q],len(S.keys[q])).permute(S.perm[q]); O[q]=X.reshape(1024,1024) if q in ('l','u') else X.reshape(1024,4)@SZ4
        t=torch.ones(1,dtype=T64)
        for _ in range(5): t=torch.outer(t,TR_).reshape(-1)
        O['l1']=O['l']@t; O['u1']=O['u']@t; return O
    def energy(S,O,G):
        e=O['l1']@supop(G.T@(S.h@G),5,5)@O['u1']; Z={}
        def X(i):
            if i not in Z: Z[i]=supop(G.T@(zdiag(10,i)[:,None]*G),5,5)
            return Z[i]
        for i,v in S.inner: e=e+3*(O['i',i,v]@X(i)@O['u1'] if i<5 else O['l1']@X(i)@O['i',i,v])
        for i,j,b in S.cross:
            if b<0: i,j=j,i
            e=e+3*((O['l'].T@X(i)@O['u'])*X(j)).sum()
        return e
TS=total_spin(10); V=torch.cat([v[m] for _,v in TS for m in range(len(v))],1); ND=[v.shape[2] for _,v in TS]
def gate(R): return V@torch.block_diag(*[r for (J,_),r in zip(TS,R) for _ in range(J+1)])@V.T
def outrho(O,R):
    """density behind the gate, per total spin (weight of one M)"""
    r=torch.einsum('a,b->ab',O['l1'],O['u1']).reshape([4]*10).reshape([2]*20).permute(*range(0,20,2),*range(1,20,2)).reshape(1024,1024); G=gate(R); r=G@r@G.T; return [sum(v[m].T@r@v[m] for m in range(len(v))) for _,v in TS]
def fit(S,O,R,secs,rounds=100,ev=40,say=print,eps=1e-3):
    t0=time.time(); last=None
    for it in range(rounds):
        rho=outrho(O,R); W=[];sc=[]
        for m,r in zip(ND,rho): p,u=torch.linalg.eigh((r+r.T)/2); W.append(u); t=torch.triu_indices(m,m,1); sc.append(1/torch.sqrt(p.clamp_min(0)[t[0]]+p.clamp_min(0)[t[1]]+eps))
        R=[w.T@r for w,r in zip(W,R)]; VW=[w for w in W]
        x=torch.zeros(sum(len(s) for s in sc),dtype=T64,requires_grad=True)
        def build(x):
            out=[]; i=0
            for m,s,w,r in zip(ND,sc,W,R):
                k=len(s); A=torch.zeros(m,m,dtype=T64)
                if k: t=torch.triu_indices(m,m,1); A=A.index_put((t[0],t[1]),x[i:i+k]*s); A=A-A.T
                i+=k; out.append(w@torch.linalg.matrix_exp(A)@r)
            return out
        opt=torch.optim.LBFGS([x],lr=1,max_iter=ev,max_eval=ev+10,history_size=40,line_search_fn='strong_wolfe',tolerance_grad=1e-9,tolerance_change=1e-12); hist=[]
        def f():
            opt.zero_grad(); e=S.energy(O,gate(build(x))); e.backward(); hist.append(float(e.detach())); return e
        opt.step(f); R=[r.detach() for r in build(x)]; e=min(hist); say(f'   round {it} {(e+S.pl)/S.n:.7f} evals {len(hist)} {time.time()-t0:.0f}s')
        if time.time()-t0>secs or (last is not None and last-e<2e-7*S.n): break
        last=e
    return R
def start(seed=0,s=.02):
    g=torch.Generator().manual_seed(seed); out=[]
    for m in ND: a=s*torch.randn(m,m,dtype=T64,generator=g); out.append(torch.linalg.matrix_exp(a-a.T))
    return out
