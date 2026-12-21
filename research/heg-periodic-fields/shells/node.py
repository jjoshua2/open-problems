import sys
sys.path.insert(0,'order')
sys.path.insert(0,'cycles')
from iterate import *
from fields import quad
libq=ct.CDLL('./shells/tensor.so')
libq.nodes.argtypes=libn.nodes.argtypes
libq.nodes.restype=None
dest=Path('order/data')
def detq(g,x,v):
    x=np.ascontiguousarray(x,dtype=float).reshape(-1,g.n*g.d)
    v=np.ascontiguousarray(v,dtype=float).reshape(-1,29)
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
    p=np.array([.018,-.009,.011,.003,.021,-.017]);w=np.r_[v,p]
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
def setup(tag):
    if tag=='fresh26':
        g,v,c=start('26_30')
        Z=np.load(cache/'fresh26.npz')
        x=Z['x'];v=np.r_[v,np.zeros(6)]
        e=Z['e'].ravel();G=Z['G'].reshape(len(e),-1);d=np.zeros((len(e),G.shape[-1]+1))
    else:
        g,v,c,*_=bank('14_30-2')
        u=np.load('order/tcs14_30.npz')['quad']
        v=np.r_[v,u,0.,0.]
        Z=np.load(cache/'targetqdraw.npz')
        x=Z['x'];d=Z['delta'];e=Z['e'].ravel()
        G=amplitude(g,x,c)[:,6:]+detq(g,x,v)[:,0,3:]
    return g,v,x,d,e,G
def sample(tag):
    g,v,x,d,e,G=setup(tag)
    z=detq(g,x,v)[:,0];h=1.e-4
    dirs=np.eye(29)[[24,26,27,28]]
    K=5e5/g.n/g.r**2
    O=[];T=[]
    for step in dirs:
        v1=detq(g,x,v+h*step)[:,0];v2=detq(g,x,v-h*step)[:,0]
        def diff(a):
            p=a[:,1]*z[:,1]*np.exp(a[:,0]-z[:,0])
            r=a[:,3:]-z[:,3:]
            return np.stack([p,-K*p*(a[:,2]-z[:,2]+((2*G+r)*r).sum(1))])
        j,t=(diff(v1)-diff(v2))/(2*h);O.append(j);T.append(t)
    np.savez(cache/('tensor'+tag),G=G,z=z,O=np.array(O).T,T=np.array(T).T)
    print(tag,'done',flush=True)
if __name__=='__main__':
    print(audit('14_30-2'),flush=True)
    for item in sys.argv[1:]:sample(item)
