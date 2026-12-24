"""two translated four-row strips with one layer of 2x2 gates on both seams: strips and gates made self-consistent"""
from plaq import *
from mpo import *
import copy
def copy_state(s,H,cls=MState):
    m=MState.__new__(MState); m.__dict__.update(s.__dict__); m.A=[{q:v.copy() for q,v in a.items()} for a in s.A]; m.setup(H); return m
class Seams2(Seams):
    def __init__(S,cols=((0,1),(2,3),(4,5),(6,7))):
        S.cols=cols; need=[]
        for i,c in enumerate(cols):
            for r in (24,0):
                need.append(tuple(r+x for x in c)); d=cols[(i+1)%len(cols)]; need.append(tuple(sorted(r+x for x in c+d)))
                for x in c: need.append(tuple(sorted([r+y for y in c]+[(16 if r else 8)+x])))
        S.need=sorted(set(need))
    def measure(S,st):
        ch=Chain(st); S.R={c:torch.tensor(rho(cluster(ch,c),len(c))) for c in S.need}; return S
    def effective(S,G):
        """operators on the clusters, whose sum of expectation values is twice the energy of a seam"""
        for c in S.R: S.R[c]=S.R[c].detach().requires_grad_(True)
        e=S.energy([g.detach() for g in G]); g=torch.autograd.grad(e,[S.R[c] for c in S.need],allow_unused=True); out={}
        for c,x in zip(S.need,g):
            if x is not None: x=x.numpy(); out[c]=(x+x.T)/2
        for c in S.R: S.R[c]=S.R[c].detach()
        return float(e.detach()),out
def fit(S,th,steps,verbose=False):
    th=th.clone().requires_grad_(True); o=torch.optim.LBFGS([th],max_iter=steps,history_size=30,line_search_fn='strong_wolfe',tolerance_grad=1e-6,tolerance_change=1e-9)
    def fn(): o.zero_grad(); e=S.energy([gate4(t) for t in th]); e.backward(); return e
    o.step(fn); return th.detach()
def inner(h):
    """bare terms of a strip that no gate touches"""
    edge=set(range(8))|set(range(24,32)); return {k:t for k,t in h.items() if k[0] not in edge and k[1] not in edge}
def terms_of(h,ops):
    U1=[(k,{p:c for p,c in co.items()}) for k,co in bare(inner(h),8.,32) if len(k)==2 or 8<=k[0]<24]
    return U1+[(c,{p:x for p,x in coefs(O,len(c)).items() if abs(x)>1e-9}) for c,O in ops.items()]
if __name__=='__main__':
    f=sys.argv[1]; D=int(sys.argv[2]); cyc=int(sys.argv[3]); cut=float(sys.argv[4]); t0=time.time(); s=load(f); h=s.hop; Hb=Mpo(32,bare(h,8.,32)); m=copy_state(s,Hb); S=Seams2().measure(m)
    f0=f.replace('.pkl','_p.pkl'); th=torch.tensor(pickle.load(open(f0,'rb'))) if len(sys.argv)<6 else torch.zeros(4,NPAR)
    HI=Mpo(32,terms_of(h,{}))
    def bulk(m):
        """energy of the untouched terms"""
        x=copy_state(m,HI); return vdot(x.heff(0).apply(x.A[0]),x.A[0])
    for c in range(cyc):
        th=fit(S,th,30 if c else 60); G=[gate4(t) for t in th]; eb=bulk(m); es=float(S.energy(G)); print('cycle',c,'E/site %.6f'%((eb+es)/32),'bulk %.4f seam %.4f'%(eb,es),'%.0fs'%(time.time()-t0),flush=True)
        e,ops=S.effective(G); H=Mpo(32,terms_of(h,ops),cut); m.setup(H); w=H.width()
        for z in range(2): x=m.sweep(D,D//6,3)
        print('   widths',max(w),'effective energy',round(x,5),'expected',round(eb+2*es,5),'%.0fs'%(time.time()-t0),flush=True); S.measure(m)
    th=fit(S,th,30); G=[gate4(t) for t in th]; eb=bulk(m); es=float(S.energy(G)); print('final E/site %.6f'%((eb+es)/32)); pickle.dump(dict(A=m.A,N=28,hop=h,U=[8.]*32,mu=None,th=th.numpy()),open(f.replace('.pkl','_fb.pkl'),'wb'))
