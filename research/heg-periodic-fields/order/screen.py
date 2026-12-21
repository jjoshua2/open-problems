import sys
sys.path.insert(0,'cycles')
from iterate import *
from flow import quad
libq=ct.CDLL('./order/quad.so')
libq.nodes.argtypes=libn.nodes.argtypes
libq.nodes.restype=None
dest=Path('order/data')
def detq(g,x,v):
    x=np.ascontiguousarray(x,dtype=float).reshape(-1,g.n*g.d)
    v=np.ascontiguousarray(v,dtype=float).reshape(-1,27)
    z=np.empty((len(x),len(v),3+x.shape[1]))
    par=g.p if len(g.p)==41 else np.r_[g.p,np.zeros(4),g.r*g.L/2]
    libq.nodes(g.n,g.r,par.ctypes.data,len(x),x.ctypes.data,len(v),v.ctypes.data,z.ctypes.data)
    return z
def bank(item):
    g,v,c=start(item.split('-')[0])
    if '-' in item:
        params=np.load(out/(item+'.npz'))
        v,c=params['node'],params['field']
        f='walk'
    else:f='init'
    z=np.load(cache/(f+item+'.npz'));x=z['x']
    return g,v,c,x,z['e'].reshape(*x.shape[:2]),z['G'].reshape(x.shape)
def audit(item):
    g,v,c,x,e,G=bank(item)
    p=np.array([.018,-.009,.011,.003]);w=np.r_[v,p]
    x=x[:5,0].copy()
    fg=detq(g,x,w)[:,0]
    dx=np.eye(g.n*g.d)*.00016
    a=detq(g,x[0]+dx,w)[:,0,0];b=detq(g,x[0]-dx,w)[:,0,0]
    grad=abs((a-b)/.00032-fg[0,3:]).max()
    lap=abs((a+b-2*fg[0,0]).sum()/.00016**2-fg[0,2])
    assert grad<.0001 and lap<.002,(grad,lap)
    scope=dict(quad=quad)
    exec(Path('modes/state.py').read_text().replace('        # One pairing','        y+=quad(xp,pos,L,u,params["quad"])\n        # One pairing'),scope)
    fn=scope['make'](instance(g))
    pp=dict(base=g.p,field=c,node=v,quad=p)
    mag=amplitude(g,x,c)[:,0]+fg[:,0]
    err=max(abs(np.array([fn(pp,g.r*t)[1] for t in x])-mag))
    assert err<1e-7,err
    t=x[0].reshape(g.n,g.d)
    vq=lambda a:quad(np,a,g.L,g.u,p)
    perm=np.arange(g.n);perm[:2]=[1,0];swap=np.roll(np.arange(g.n),g.u)
    q=vq(t)
    sym=max(abs(z).max() for z in [vq(t[perm])-q[perm],vq(-t)+q,vq(t[swap])-q[swap],vq(t+1.123)-q,q.sum(0),vq(t+np.eye(g.n,g.d)*g.L)-q,quad(np,t[:2],g.L,1,p)])
    assert sym<1e-10
    return dict(grad=grad,lap=lap,err=err,sym=sym)
def fit(g,x,e,G,v,c,full=False):
    n=len(e);h=1.e-5;K=5e5/g.n/g.r**2
    ids=np.arange(27) if full else np.arange(23,27)
    w=np.r_[v,np.zeros(4)]
    z=detq(g,x,np.vstack([w,w+h*np.eye(27)[ids]]))
    R=z[:,1:,1]*z[:,:1,1]*np.exp(z[:,1:,0]-z[:,:1,0])
    dg=z[:,1:,3:]-z[:,:1,3:]
    T=-R*(K/h)*(z[:,1:,2]-z[:,:1,2]+((2*G[:,None,:]+dg)*dg).sum(2))
    O=(R-1)/h;O-=O.mean(0)
    e=e-e.mean()
    N=O.T@(T+e[:,None]*O)/n;N=(N+N.T)/2
    cap=6 if g.d==3 else 1.5
    mu=np.vstack([raw(g,q)[:,:,0].copy() for q in chunks(x,384)]).mean(0)
    H=np.zeros((len(mu),len(mu)));F=[]
    for q in chunks(x,384):
        z=raw(g,q)
        a=z.transpose(0,2,1)@c[:-1]
        b=(a[:,0]+c[-1])/cap
        p=(1+b**6)**(-7/6);dp=-7*p*b**5/(cap*(1+b**6))
        f=z[:,:,0]-mu
        U=z[:,:,1:]*p[:,None,None]+(dp[:,None]*f)[:,:,None]*a[:,None,1:]
        W=U.transpose(0,2,1).reshape(-1,len(mu))
        H+=K*(W.T@W)/n
        F.append(p[:,None]*f)
    F=np.vstack(F);F-=F.mean(0)
    C=(T+2*e[:,None]*O).T@F/n
    B=2*(F.T*e)@F/n
    L=np.linalg.inv(np.linalg.cholesky(H+.0005*np.diag(H.diagonal())))
    d,R=np.linalg.eigh(L@B@L.T)
    Q=(L.T@R/(1+d.clip(0)))@R.T@L
    f=O.T@e/n;b=F.T@e/n
    def solve(nid,amp):
        l=np.array(nid,dtype=int)
        u=np.zeros(27);a=np.zeros(len(b));strength=0.
        if len(l):
            M=N[np.ix_(l,l)];D=np.sqrt(M.diagonal().clip(.001))
            A=M/D/D[:,None]
            reg=max(.01,.01-np.linalg.eigvalsh(A).min())
            P=np.linalg.inv(A+np.eye(len(D))*reg)/D/D[:,None]
            u[ids[l]]=-P@f[l]
            if amp:
                w,V=np.linalg.eigh(P)
                S=V*np.sqrt(w.clip(0));J=C[l].copy()
                strength=np.linalg.eigvalsh(S.T@J@Q@J.T@S).max()
                J*=min(1,np.sqrt(.85/max(strength,1e-9)))
                u[ids[l]]=np.linalg.solve(np.eye(len(l))-P@J@Q@J.T,P@(J@Q@b-f[l]))
                a=-Q@(b+J.T@u[ids[l]])
        elif amp:a=-Q@b
        return np.r_[u,a,-mu@a]
    if full:return {'old':solve(range(23),1),'new':solve(range(27),1)}
    return {k:solve(l,h) for k,l,h in [('charge',[0,2],0),('spin',[1,3],0),('node',range(4),0),('amp',[],1),('joint',range(4),1)]}
def score(g,x,e,G,v,c,steps):
    h=x.shape[:2]
    x=x.reshape(-1,g.n*g.d);G=G.reshape(x.shape);e=e.flatten()
    K=5e5/g.n/g.r**2
    w=np.r_[v,np.zeros(4)]
    det=detq(g,x,w)[:,0]
    def field(b):return calc(g,x,b) if g.d==3 else layer(g,b,6,x)
    a=field(c)
    def tab(w,y):return np.stack([w,w*y],1).reshape(*h,2)
    ref=tab(np.ones_like(e),e);tabs={};result={}
    for k,u in steps.items():
        z=detq(g,x,w+u[:27])[:,0] if u[:27].any() else det
        d=field(c+u[27:])-a if u[27:].any() else a*0
        dg=z[:,3:]-det[:,3:]
        t=e-K*(z[:,2]-det[:,2]+((2*G+dg)*dg).sum(1)-(d[:,2:]**2).sum(1))
        wt=np.exp(2*(z[:,0]-det[:,0]+d[:,0]))
        tb=tab(wt,t);tabs[k]=tb
        result[k]=dict(gain=pair(ref,tb),ess=wt.mean()**2/(wt@wt/len(wt)),peak=wt.max()/wt.mean(),flips=int((z[:,1]!=det[:,1]).sum()),step=u.tolist())
    for a,b in [('amp','joint'),('old','new')]:
        if a in tabs:result[b+'_over_'+a]=pair(tabs[a],tabs[b])
    return result
def run(item,full):
    g,v,c,x,e,G=bank(item)
    t=len(x)//2
    stride=2 if '-' in item else 1
    a=audit(item); print(item,a,flush=True)
    sl=np.s_[:t,::stride]
    steps=fit(g,x[sl],e[sl].flatten(),G[sl].reshape(-1,g.n*g.d),v,c,full)
    sl=np.s_[t:,::stride]
    ans=score(g,x[sl],e[sl],G[sl],v,c,steps)
    print(item,[(k,np.round(v['gain'] if isinstance(v,dict) else v,3)) for k,v in ans.items()],flush=True)
    (dest/(('full' if full else 'quad')+item+'.json')).write_text(json.dumps(dict(check=a,results=ans),indent=1))
if __name__=='__main__':
    for item in sys.argv[1:]:
        if item!='--full':run(item,'--full' in sys.argv)
