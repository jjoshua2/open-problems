"""self-consistent strip and eight-spin gates, exact field: mfloop.py --H --m --state --init --out --time"""
import sys,argparse; a=argparse.ArgumentParser()
for k,d in dict(init='',state='',out='o.pkl').items(): a.add_argument('--'+k,default=d)
for k,d in dict(m=60,n=60,git=25,sweeps=2,seed=1,H=6,time=90,th=2,hist=8).items(): a.add_argument('--'+k,type=int,default=d)
for k,d in dict(g=.68,tol=3e-3,mix=1.).items(): a.add_argument('--'+k,type=float,default=d)
A=a.parse_args(); sys.argv=['x']
from link import *; import meanfield as mf; torch.set_num_threads(A.th)
class Seam:
    """energy of everything the gates touch, as a function of path values and gate parameters"""
    def __init__(S,H,g):
        S.H,S.g,S.n,S.R=H,g,2*H,H//2; S.L=Link(H,g); k=S.L.keys(); R=S.R; S.keys={q:k[q] for q in [('h',0),('h',R-1),('v',0),('v',R-2)]}; S.sorted={q:tuple(sorted(v)) for q,v in S.keys.items()}
        S.perm={q:[S.sorted[q].index(p) for p in v] for q,v in S.keys.items()}
        P=S.L.P; S.plain={}
        def add(p,q,w): p,q=sorted((p,q)); m=p//S.n*S.n; S.plain[p-m,q-m]=w
        for r in range(1,R-1):
            for i,j in INTRA: add(P(0,r)[i],P(0,r)[j],'g')
            for i,j,w in RIGHT: add(P(0,r)[i],P(1,r)[j],w)
        for r in range(1,R-2):
            for i,j,w in UP: add(P(0,r)[i],P(0,r+1)[j],w)
    def values(S,AL):
        P=mf.Paths(AL); E={}; S.ops={}
        for q,key in S.sorted.items(): v,pL,pR=P.values(key); E[q]={h:torch.tensor(x) for h,x in v.items()}; S.ops[q]=mf.operators(pL,pR,4,4)
        S.pl={'1':0.,'g':0.}; seen={}
        for (p,q),w in S.plain.items(): v,_,_=P.values((p,q)); X=mf.density({h:torch.tensor(x) for h,x in v.items()},mf.operators(*P.values((p,q))[1:],1,1),2); S.pl[w]+=float((X*SS.reshape(4,4)).sum())
        return E
    def dens(S,E): return {q:mf.density(E[q],S.ops[q],8).permute(S.perm[q]).reshape(256,256) for q in S.keys}
    def touched(S,O,p):
        """(dimer part, square part) per period of a strip, without the plain bonds"""
        R=S.R; G=gate(rot(p)); tr=N.TR; t4=torch.einsum('a,b,c,d->abcd',tr,tr,tr,tr).reshape(-1); T,B=O['h',R-1],O['h',0]; top,bot=T@t4,B@t4; e={'1':0.,'g':0.}
        for w in '1g': e[w]=e[w]+top@supop(G.T@H8[w]@G,4,4)@bot
        X=supop(torch.einsum('xa,kx,xb->kab',G,Z8,G),4,4); M=T.T@X@B
        for i,j,w in RIGHT: e[w]=e[w]+3*(M[i]*X[j]).sum()+3*(M[4+i]*X[4+j]).sum()
        up=torch.einsum('l,klu->ku',top,X[4:]); low=torch.einsum('klu,u->kl',X[:4],bot)
        for i,j,w in UP:
            if R==2: e[w]=e[w]+3*up[i]@O['v',0]@low[j]
            else: e[w]=e[w]+3*up[i]@O['v',0]@Z4[j]+3*Z4[i]@O['v',R-2]@low[j]
        return e['1'],e['g']
    def optimise(S,E,p,iters):
        O={q:x.detach() for q,x in S.dens(E).items()}; p=p.clone().requires_grad_(True); opt=torch.optim.LBFGS([p],lr=1,max_iter=iters,history_size=40,line_search_fn='strong_wolfe',tolerance_grad=1e-8,tolerance_change=1e-11)
        def f(): opt.zero_grad(); d,s=S.touched(O,p); e=d+S.g*s; e.backward(); return e
        opt.step(f); return p.detach()
    def field(S,E,p):
        """coefficients {key: {h: matrix}}, the energy parts per site"""
        E={q:{h:x.clone().requires_grad_(True) for h,x in v.items()} for q,v in E.items()}; d,s=S.touched(S.dens(E),p); (d+S.g*s).backward(); return {q:{h:x.grad.numpy() for h,x in v.items()} for q,v in E.items()},(float(d)+S.pl['1'])/S.n,(float(s)+S.pl['g'])/S.n
    def operator(S,c,tol): return mf.Field(S.n,{b:(S.g if w=='g' else 1.) for b,w in S.plain.items()},[(S.sorted[q],c[q],S.ops[q][2],S.ops[q][3]) for q in S.keys],tol)
def setfield(S,F):
    S.H=F; S.L=S.empty(); S.R=S.empty(); [(S.left(),S.right()) for _ in range(3)]
if __name__=='__main__':
    t0=time.time(); H=A.H; L=Seam(H,A.g); n=L.n
    S=pickle.load(open(A.state,'rb'))[0]; keys=None; best=(0,0); p=None; X=[];Rr=[]
    if A.init: z=pickle.load(open(A.init,'rb')); p=z[2]
    if p is None: p=torch.load('q_6.pt')
    E=L.values(S.AL); L_ops=L.ops; p=L.optimise(E,p,40); c,d,s=L.field(E,p); print('start %.6f crossing %.6f'%(d+A.g*s,(-.375-d)/s),S.size(),f'{time.time()-t0:.0f}s',flush=True)
    order=[(q,h) for q in L.keys for h in c[q]]; scale={(q,h):np.outer(1/L.ops[q][4][h],1/L.ops[q][5][h]) if 0 else 1. for q,h in order}
    vec=lambda c: np.concatenate([(c[q][h]).ravel() for q,h in order])
    def unvec(v):
        out={}; i=0
        for q,h in order: sh=c[q][h].shape; k=sh[0]*sh[1]; out.setdefault(q,{})[h]=v[i:i+k].reshape(sh); i+=k
        return out
    cur=vec(c); W0=None
    for it in range(A.n):
        F=L.operator(unvec(cur),A.tol); setfield(S,F); t1=time.time()
        if S.size()[0]<A.m: S.expand(A.m)
        for _ in range(A.sweeps): S.sweep()
        t2=time.time(); E=L.values(S.AL); p=L.optimise(E,p,A.git); c,d,s=L.field(E,p); e=d+A.g*s; new=vec(c); res=new-cur; t3=time.time()
        if e<best[0]: best=(e,(-.375-d)/s); pickle.dump((S,unvec(cur),p),open(A.out,'wb'))
        print(it,S.size(),'%.6f crossing %.6f'%(e,(-.375-d)/s),'res %.4f of %.3f'%(np.linalg.norm(res),np.linalg.norm(new)),'channels',max(sum(q.values()) for q in F.count),f'sweeps {t2-t1:.1f}s rest {t3-t2:.1f}s, t={time.time()-t0:.0f}',flush=True)
        if time.time()-t0>A.time: break
        X=(X+[cur])[-A.hist:]; Rr=(Rr+[res])[-A.hist:]; x=cur+A.mix*res
        if len(X)>1: dR=np.diff(np.array(Rr),axis=0).T; dX=np.diff(np.array(X),axis=0).T; g=np.linalg.lstsq(np.vstack([dR,1e-2*np.linalg.norm(dR)*np.eye(dR.shape[1])]),np.r_[res,np.zeros(dR.shape[1])],rcond=None)[0]; x=cur+A.mix*res-(dX+A.mix*dR)@g
        cur=x
    print('best %.6f crossing %.6f'%best)
