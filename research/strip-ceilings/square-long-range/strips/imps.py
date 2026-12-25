"""dense evaluation of strings in an infinite strip state, and the energy per site of the joined strips"""
from lr import *; import sys, pickle, time
sys.path.insert(0,'/home/user/sq')
class Dense:
    """uniform state, one column a period: A[y] of shape (2, Dl, Dr), left-orthonormal; rho the right fixed point"""
    def __init__(S,strip,dt=torch.float64):
        H=S.H=strip.W; A=[]
        lab=[sorted(strip.dims(y)) for y in range(H)]; dim=[strip.dims(y) for y in range(H)]
        off=[]
        for y in range(H):
            o={}; m=0
            for q in lab[y]: o[q]=m; m+=dim[y][q]
            off.append((o,m))
        for y in range(H):
            ol,ml=off[y-1]; or_,mr=off[y]; a=torch.zeros(2,ml,mr,dtype=torch.float64)
            for s in (0,1):
                for c,(r,m) in strip.AL[y][s].items(): a[s,ol[r]:ol[r]+m.shape[0],or_[c]:or_[c]+m.shape[1]]=torch.tensor(m,dtype=torch.float64)
            A.append(a)
        S.A=A; S.fix(); S.A=[a.to(dt) for a in S.A]; S.R=S.R.to(dt)
    def fix(S,tol=1e-10):
        H=S.H
        # exact isometries, then the right fixed point
        for y in range(H):
            a=S.A[y]; m=a.reshape(-1,a.shape[2]); q,r=torch.linalg.qr(m); d=torch.sign(torch.diagonal(r)); S.A[y]=(q*d).reshape(a.shape)
        D=S.A[0].shape[1]; R=torch.eye(D,dtype=S.A[0].dtype)/D
        for k in range(2000):
            q=R
            for a in reversed(S.A): q=(a@q@a.transpose(1,2)).sum(0)
            q=(q+q.T)/2; q=q/torch.trace(q); d=float((q-R).norm()); R=q
            if d<tol: break
        S.R=R; S.iters=k
    def expect(S,M):
        """M: (B, columns, H, 2, 2) real matrices on a window; expectation values (B,)"""
        B,nc=M.shape[:2]; E=None
        for x in range(nc):
            for y in range(S.H):
                a=S.A[y]; m=M[:,x,y]
                if E is None: Ea=a[None].expand(B,-1,-1,-1)
                else: Ea=E[:,None]@a[None]
                Ea=torch.einsum('bst,btlr->bslr',m,Ea); E=a.reshape(-1,a.shape[2]).T@Ea.reshape(B,-1,a.shape[2])
        return (E*S.R[None]).sum((1,2))
RJ=RE['J']
def matrices(req,cp,H,edge,dt=torch.float64):
    """requests -> real matrices on the window, and the factor from every explicit Y = -i J"""
    R=cp.R; cols=list(range(-R,R+2)); r=cp.r; I=RE['I']; M=[]; fac=[]
    for ops,fl in req:
        ops=dict(ops); f=1.+0j; rows=[]
        for x in cols:
            for y in range(H):
                a=H-1-y if edge=='t' else y; s=(x,a); o=ops.get(s); m=I
                if o in ('X','Z'): m=RE[o]
                else:
                    if a<r and fl:
                        t=angles(cp,fl,s)
                        if not isinstance(t,float): m=torch.cos(t)*I+torch.sin(t)*RJ
                    if o=='Y': m=RJ@m; f*=-1j
                rows.append(m)
        M.append(torch.stack(rows).reshape(len(cols),H,2,2)); fac.append(f)
    return torch.stack(M).to(dt),torch.tensor(fac)
def canonical(ops,flips):
    """None if the value vanishes for a real parity-even state; otherwise key and sign"""
    nX=sum(p=='X' for p in ops.values()); nY=sum(p=='Y' for p in ops.values())
    if nX%2 or (not flips and nY%2): return None
    fl=tuple(sorted(flips)); sg=1.
    if fl and fl[0][1]<0: fl=tuple((q,-t) for q,t in fl); sg=(-1.)**nY
    return (tuple(sorted(ops.items())),fl),sg
def seam_plan(r,phi):
    """list of (name, weight, coefficient tensor, complex factor, request a, request b)"""
    index={}; plan={}
    def ask(ops,flips):
        c=canonical(ops,flips)
        if c is None: return None
        k,sg=c
        if k not in index: index[k]=len(index)
        return index[k],sg
    for name,lo,up,h,w in terms(1):
        for sl,su,c in dressed(lo,up,h,phi):
            fl=[(q,p) for q,p in zip(lo,sl) if p in 'XZ']; fu=[(q,p) for q,p in zip(up,su) if p in 'XZ']; dl={q:'Y' for q,p in zip(lo,sl) if p=='Y'}; du={q:'Y' for q,p in zip(up,su) if p=='Y'}
            acc={}
            for ss in itertools.product((1,-1),repeat=len(fl)):
                for tt in itertools.product((1,-1),repeat=len(fu)):
                    co=1.+0j
                    for (q,p),s in zip(fl,ss): co*=(s/1j if p=='X' else 1.)
                    for (q,p),s in zip(fu,tt): co*=(s/1j if p=='X' else 1.)
                    for zl in itertools.product('ZX',repeat=len(fl)):
                        for zu in itertools.product('ZX',repeat=len(fu)):
                            a=ask({**{q:z for (q,_),z in zip(fl,zl)},**dl},[(q,t) for (q,_),t in zip(fu,tt)])
                            if a is None: continue
                            b=ask({**{q:z for (q,_),z in zip(fu,zu)},**du},[(q,s) for (q,_),s in zip(fl,ss)])
                            if b is None: continue
                            cc=co*a[1]*b[1]
                            for z,s in zip(zl,ss): cc*=(.5 if z=='Z' else .5j*s)
                            for z,s in zip(zu,tt): cc*=(.5 if z=='Z' else .5j*s)
                            k=(a[0],b[0]); acc[k]=acc.get(k,0)+cc
            for (a,b),cc in acc.items():
                if abs(cc)>1e-14: plan.setdefault(name,[]).append((w,c,cc,a,b))
    return list(index),plan
class Joined:
    def __init__(S,D): S.D=D; S.H=D.H; S.local()
    def local(S):
        """densities of the in-strip bonds without gates"""
        H=S.H; reqs=[]; S.bonds=[]
        for y in range(H):
            S.bonds.append(((0,y),(1,y)))
            if y<H-1: S.bonds.append(((0,y),(0,y+1)))
        M=[]
        for i,j in S.bonds:
            for c in 'XJZ': m=RE['I'].repeat(2,H,1,1); m[i[0],i[1]]=RE[c]; m[j[0],j[1]]=RE[c]; M.append(m)
        v=S.D.expect(torch.stack(M).to(S.D.R.dtype)).reshape(-1,3); S.loc={b:(float(x),-float(y),float(z)) for b,(x,y,z) in zip(S.bonds,v)}
        S.bare=sum((-x+y-z)/4 for x,y,z in S.loc.values())/H
    def energy(S,cps,phis,detail=False):
        """cps, phis: {'t','b'}; energy per site"""
        H=S.H; E=0.; parts={}; f={}
        for e in ('t','b'):
            cp,phi=cps[e],phis[e]; req,plan=seam_plan(cp.r,phi)
            extra=[]
            for (i,j) in S.bonds:          # strings on the neighbour from in-strip bonds with opposite flips
                k=[(x,H-1-y if e=='t' else y) for x,y in (i,j)]
                if min(k[0][1],k[1][1])==0 or min(k[0][1],k[1][1])>=cp.r: continue
                extra.append(((i,j),((),tuple(zip(k,(1,-1))))))
            M,fac=matrices(req+[q for _,q in extra],cp,H,e,S.D.R.dtype); v=S.D.expect(M)*fac
            for q,x in zip([b for b,_ in extra],v[len(req):]): f[q]=f.get(q,1.)*x.real
            for name,l in plan.items():
                t=sum((w*c*(cc*v[a]*v[b]).real) for w,c,cc,a,b in l); parts[name+e]=t; E=E+t
        for (i,j) in S.bonds:
            if 0 in (i[1],j[1]) or H-1 in (i[1],j[1]): continue
            x,y,z=S.loc[i,j]; E=E+(-(x+z)*f.get((i,j),1.)+y)/4
        return (E/H,parts,f) if detail else E/H
def fit(J,R,r,x0=None,it=40,log=print,max_eval=60):
    """couplings and rung angles of both edges, L-BFGS"""
    n=len(Coupling(R,r).keys); x=(torch.zeros(2*n+2) if x0 is None else x0.clone()).requires_grad_(True); t0=time.time(); cnt=[0]
    opt=torch.optim.LBFGS([x],max_iter=it,max_eval=max_eval,history_size=20,line_search_fn='strong_wolfe',tolerance_grad=1e-7,tolerance_change=1e-10)
    def split(x): return {'t':Coupling(R,r,x[:n]),'b':Coupling(R,r,x[n:2*n])},{'t':x[2*n],'b':x[2*n+1]}
    def fn():
        opt.zero_grad(); e=J.energy(*split(x)); e.backward(); cnt[0]+=1
        if cnt[0]%5==1: log(cnt[0],'%.6f'%float(e.detach()),f'{time.time()-t0:.0f}s',flush=True)
        return e
    opt.step(fn); return x.detach(),split
