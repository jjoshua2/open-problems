"""both gate layers on a given strip state: qgopt.py state H seconds out [start G | start both] [tol] [threads]"""
import sys,time; ARG=sys.argv[1:]; from qg import *; import meanfield as mf
class Rows:
    """keys and densities of the edge rows of a strip of H rows (site order column by column)"""
    def __init__(S,H,g):
        S.H,S.g,S.n,S.R=H,g,2*H,H//2; col=lambda q: H*q      # column q starts at position H q; blocks are columns (2x, 2x+1)
        S.k12={'l':[col(q)+r for q in range(1,7) for r in (H-2,H-1)],'u':[col(q)+r for q in range(1,7) for r in (0,1)]}
        S.k9={('l',0):[col(q)+r for q in range(1,5) for r in (H-2,H-1)]+[col(2)+H-3],('l',1):[col(q)+r for q in range(1,5) for r in (H-2,H-1)]+[col(3)+H-3],
              ('u',0):[col(q)+r for q in range(1,5) for r in (0,1)]+[col(2)+2],('u',1):[col(q)+r for q in range(1,5) for r in (0,1)]+[col(3)+2]}
        P=lambda x,r: [2*H*x+p for p in (2*r,H+2*r,2*r+1,H+2*r+1)]; S.plain={}
        def add(p,q,w): p,q=sorted((p,q)); m=p//S.n*S.n; S.plain[p-m,q-m]=w
        for r in range(1,S.R-1):
            for i,j in INTRA: add(P(0,r)[i],P(0,r)[j],'g')
            for i,j,w in RIGHT: add(P(0,r)[i],P(1,r)[j],w)
        for r in range(1,S.R-2):
            for i,j,w in UP: add(P(0,r)[i],P(0,r+1)[j],w)
    def values(S,AL,which=None):
        P=mf.Paths(AL,np.float32); S.ops={}; E={}
        for k,v in [(k,v) for d in (S.k12,S.k9) for k,v in d.items()]:
            if which and k not in which: continue
            key=tuple(sorted(v)); x,pL,pR=P.values(key); E[k]={h:torch.tensor(np.asarray(e,np.float64)) for h,e in x.items()}; S.ops[k]=mf.operators(pL,pR,len(key)//2,len(key)-len(key)//2)
        S.pl={'1':0.,'g':0.}
        for (p,q),w in S.plain.items(): v,pL,pR=P.values((p,q)); X=mf.density({h:torch.tensor(x) for h,x in v.items()},mf.operators(pL,pR,1,1),2); S.pl[w]+=float((X*SS.reshape(4,4)).sum())
        return E
    def dens(S,E):
        zz=torch.tensor(SZ.reshape(4)); L=mf.density(E['l'],S.ops['l'],12).reshape([16]*6); U=mf.density(E['u'],S.ops['u'],12).reshape([16]*6); inn={}
        for k,v in S.k9.items(): key=sorted(v); X=mf.density(E[k],S.ops[k],9); inn[k]=torch.tensordot(X,zz,dims=([key.index(v[-1])],[0])).reshape(256,256)
        return L,U,[inn['l',0],inn['l',1]],[inn['u',0],inn['u',1]]
def optimise(E,p,secs,g,iters=100000,sym=True,S_=None,say=print):
    t0=time.time(); p=p.detach().clone().requires_grad_(True); opt=torch.optim.LBFGS([p],lr=1,max_iter=iters,max_eval=10**6,history_size=60,line_search_fn='strong_wolfe',tolerance_grad=1e-9,tolerance_change=1e-12); k=0; best=[1e9,None]; last=0
    class Stop(Exception): pass
    def fn():
        nonlocal k,last; opt.zero_grad(); x=p@S_.T if S_ is not None else p; e=energy(E,x[0],x[1],g,sym=sym,fast=True); e.backward(); k+=1
        if float(e)<best[0]: best[0]=float(e); best[1]=x.detach().clone()
        if time.time()-last>10: say(f'   {k} evaluations {best[0]:.6f} |g| {float(p.grad.norm()):.5f} {time.time()-t0:.0f}s'); last=time.time()
        if time.time()-t0>secs: raise Stop
        return e
    try: opt.step(fn)
    except Stop: pass
    return best[1],k
if __name__=='__main__':
    H=int(ARG[1]); g=.68; torch.set_num_threads(int(ARG[6]) if len(ARG)>6 else 4); S=pickle.load(open(ARG[0],'rb'))[0]; t0=time.time(); R=Rows(H,g); EV=R.values(S.AL); print('path values',f'{time.time()-t0:.1f}s',flush=True)
    L,U,Li,Ui=R.dens(EV); print('densities',f'{time.time()-t0:.1f}s',flush=True); tol=float(ARG[5]) if len(ARG)>5 else 1e-2; Ed=Edge(L,U,Li,Ui,tol); print('ranks',[len(q) for x in Ed.q for q in x])
    z=torch.load(ARG[4]); p=torch.stack([.003*torch.randn(NPT,dtype=T64,generator=torch.Generator().manual_seed(0)),z.reshape(-1)[-NPT:]]) if not isinstance(z,list) and z.dim()==1 else torch.stack(list(z)); M=reversal(); proj=(torch.eye(NPT,dtype=T64)+M)/2
    def show(E,p,name):
        with torch.no_grad(): t=time.time(); x=energy(E,p[0],p[1],g,parts=True); d,s=(float(x['1'])+R.pl['1'])/R.n,(float(x['g'])+R.pl['g'])/R.n; print(name,'energy %.6f crossing %.6f'%(d+g*s,(-.375-d)/s),f'{time.time()-t:.1f}s',flush=True)
    show(Ed,p,'start'); p=p@proj.T; show(Ed,p,'start, half turn symmetric'); p,k=optimise(Ed,p,float(ARG[2]),g,S_=proj); show(Ed,p,'end'); torch.save(p,ARG[3]); Ed=Edge(L,U,Li,Ui,1e-3); print('ranks',[len(q) for x in Ed.q for q in x]); show(Ed,p,'smaller tolerance')
