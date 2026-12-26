"""An unbiased edge numerator for a bounded diagonal energy filter. All E reported per site."""
from sampler import State, load, vectors, jk, stats
import numpy as np
import sys,time

def hop(X,nn,seed):
    # Each orientation of every valid kinetic edge is equally likely given x.
    r=np.random.default_rng(seed)
    y=X.copy()
    m=np.empty(X.shape[:-1]+(5,),int)
    for idx in np.ndindex(X.shape[:-1]):
        x=X[idx]
        t=np.array([1,2])[:,None,None]
        s,i,j=np.nonzero(((x[None,:,None]&t)!=0) & ((x[nn][None]&t)==0))
        n=len(i)
        k=r.integers(n)
        bit=1<<int(s[k])
        a=int(i[k]); b=int(nn[a,j[k]])
        sign=1-2*(np.count_nonzero(x[min(a,b)+1:max(a,b)]&bit)%2)
        y[idx][a]^=bit
        y[idx][b]^=bit
        m[idx]=[n,sign,a,b,bit]
    return y,m

def evaluate(st,X,shifts):
    return st.orbit(X) if shifts==8 else st.val(X)[...,None,:]

def parents(ly,seed,nc,ns,burn,thin,shifts):
    start=time.time()
    st=State(load(ly))
    name=f'{ly}_{seed}'
    X,ll,info=st.sample(nc,seed,ns,burn,thin)
    print(name,'sample',time.time()-start,info,flush=True)
    np.savez(name+'_x',X=X,ll=ll,info=info)
    o=evaluate(st,X,shifts)
    print(name,'energy',time.time()-start,'drift',abs(o[...,0,0]-ll).max(),flush=True)
    np.savez(name,o=o)

def neighbors(ly,seed,shifts,stride=1):
    start=time.time()
    name=f'{ly}_{seed}'
    X=np.load(name+'_x.npz')['X']
    assert len(X)%stride==0
    st=State(load(ly))
    # Uniform random phase within each group of adjacent draws per independent chain.
    rows=np.arange(0,len(X),stride)[:,None]+np.random.default_rng(seed+20000).integers(stride,size=(len(X)//stride,X.shape[1]))
    y,m=hop(X[rows,np.arange(X.shape[1])],st.d['nn'],seed+10000)
    o=evaluate(st,y,shifts)
    np.savez(name+'_edge',o=o,m=m,rows=rows,stride=stride)
    print(name,'edge',time.time()-start,flush=True)

def signed(o):
    a,h,norm=vectors(o)
    b=a.sum(-1)
    if np.any(b==0): raise ArithmeticError('exact cancellation')
    return np.log(abs(b))+norm[...,0],np.sign(b),h.sum(-1)/b,b*b

def data(ly,seed,alpha=.12,tau=1.5,ref=None):
    name=f'{ly}_{seed}'
    q=np.load(name+'_edge.npz')
    rows,m,oy,stride=[q[k] for k in ('rows','m','o','stride')]
    ox=np.load(name+'.npz')['o'][:,:,:oy.shape[-2]]
    L=6*ly
    if ref is None: ref={16:-.760047,32:-.758635}[ly]
    assert len(ox)==len(rows)*stride
    l,s,e,w=signed(ox)
    ly0,sy,ey,_=signed(oy)
    j=(rows,np.arange(ox.shape[1]))
    dl=-np.abs(ly0-l[j])
    r=np.exp(dl)
    kappa=r/(1+r*r)*m[...,1]*s[j]*sy
    g=np.tanh((e-ref)*L/tau)
    gy=np.tanh((ey-ref)*L/tau)
    f=1-alpha*g
    c=np.zeros_like(w)
    c[j]=stride*w[j]*m[...,0]/L*kappa*(alpha*(gy-g[j]))**2
    # Columns N0, W0, N1, W1, unsigned edge cost, signed edge cost, diagonal change
    mat=np.stack([w*e,w,w*f*f*e+c,w*f*f,abs(c),c,w*(f*f-1)*(e-ref)],-1)
    return mat,kappa

def summarize(mat):
    n,w=mat[...,[0,2]],mat[...,[1,3]]
    E,z=jk(n,w)
    print('E',E,'SE',np.linalg.norm(z,axis=0),'diff',E[1]-E[0],'+-',np.linalg.norm(z[:,1]-z[:,0]))
    upper=mat[...,2]-mat[...,5]+mat[...,4]
    u,v=jk(np.stack([mat[...,0],upper],-1),w)
    print('unsigned',u[1]-u[0],np.linalg.norm(v[:,1]-v[:,0]),'ESS frac',w.mean((0,1))**2/(w*w).mean((0,1)))
    print('edge/w',mat[...,5].sum()/w[...,1].sum(),'max abs frac',abs(mat[...,5]).max()/mat[...,4].sum(),flush=True)
if __name__=='__main__':
    ly,seed,shifts,stride,*args=map(int,sys.argv[1:])
    if args: parents(ly,seed,*args,shifts)
    neighbors(ly,seed,shifts,stride)
    summarize(data(ly,seed)[0])
