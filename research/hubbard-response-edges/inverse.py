"""Exploratory two-parameter response filter. Training and direct checks are separate."""
import sys
import numpy as np
from analyze import vectors,paired,save
from joint import data,project,kernel,cost
from direct_stats import parts,ingredients,evaluate

def basis(o,v,ly,orbit):
    # v is the component ratio bare / corrected. Form the two signed sums first.
    a,_=vectors(o)
    w=[1.]*8 if ly==16 else [1.,np.sqrt(2.),1.]
    if not orbit and o.shape[-2]==1:w=[1.]
    def window(t):
        if orbit:return sum(c*np.roll(t,-b,axis=-1) for b,c in enumerate(w))
        return t@w
    r=(1-window(a*v)/window(a))/.5
    return np.stack([r/(1+r*r),r*r/(1+r*r)],-1)

def archive(ly):
    D=np.load(f'inverse_fit{ly}.npz')
    seeds=(735,791,933,1619 if ly==16 else 1613)
    x,y,rows,m=data(ly,seeds)
    V=np.concatenate([D[str(s)] for s in seeds],1)
    b=basis(x,V[:len(x)],ly,True);t=basis(y,V[len(x):],ly,True)
    shifts=range(8) if ly==16 else {0:1.,1:np.sqrt(2.),2:1.}
    K=kernel(x,y,rows,m,ly,shifts)
    def apply(c):
        cand=cost(K,1+b@c,1+t@c)
        base=cost(K,np.ones_like(b[...,0]),np.ones_like(t[...,0]))
        return np.concatenate([base[...,:2],cand],axis=-1)
    return apply

def check(ly):
    d=parts(ly)
    v=[np.load(f'inverse{ly}_part{k}.npz') for k in range(2 if ly==16 else 4)]
    def feat(s):return basis(d[s],np.concatenate([t[s] for t in v]),ly,False)
    b,t=feat('x'),feat('y')
    args=ingredients(ly,d)
    return lambda c:evaluate(args,1+b@c,1+t@c)

def fit(objectives):
    # Quadratic form E(new)-E(old) times new norm / old norm.
    # Average signed and absolute hopping costs for regularization, then
    # add a small isotropic ridge. Enforce a uniform 10% amplitude budget.
    def f(a,b):
        v=[]
        for apply in objectives:
            x,w,y,u,j,k=apply([a,b]).sum((0,1))
            v.append((y-u*x/w+.5*(j-k))/w)
        return np.mean(v)+.001*(a*a+b*b)
    plus=np.array([f(1,0),f(0,1)])
    minus=np.array([f(-1,0),f(0,-1)])
    H=np.diag(plus+minus-2*f(0,0))
    H[1,0]=H[0,1]=f(1,1)-plus.sum()+f(0,0)
    assert np.linalg.eigvalsh(H)[0]>0
    c=np.linalg.solve(H,(minus-plus)*.5)
    return c/max(1,(.5*abs(c[0])+abs(c[1]))/.10)

def run(group,cells):
    ar={n:archive(n) for n in cells}
    common=fit(list(ar.values()))
    rows=[]
    for n in cells:
        f=ar[n] if group=='fit' else check(n)
        for name,c in [('quadratic',[0.,.06]),('specific',fit([ar[n]])),('pooled',common)]:
            z=paired(f(c))
            print(n,name,np.round(c,6),'gain/se/abs, 1e-6',np.round([-z['delta']*1e6,z['delta_se']*1e6,
                -z['unsigned_delta']*1e6],2),flush=True)
            rows.append(dict(group=group,ly=n,rule=name,beta=c[0],gamma=c[1],**z))
    if len(cells)==2:save('inverse_'+group+'.csv',rows)
if __name__=='__main__':run(sys.argv[1],list(map(int,sys.argv[2:])) or [16,32])
