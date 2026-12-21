import sys
sys.path.insert(0,'melt')
from draw import *
import draw
from scipy.linalg import eigh
dest=Path('order/data')
so=ct.CDLL('./order/libfour.so')
so.four.argtypes=[ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p];so.four.restype=None
def feat(x):
    x=np.ascontiguousarray(x)
    y=np.zeros((len(x),10,x.shape[1]+1))
    so.four(x.shape[1]//2,len(x),x.ctypes.data,y.ctypes.data)
    return y
def data(tag):
    y=np.load(cache/(tag+'.npy'));n=(y.shape[2]-7)//2;r=20 if tag.endswith('_20') else 30
    p=draw.weights2(n,r);g=SimpleNamespace(n=n,u=n//2,d=2,r=r,L=np.sqrt(n*np.pi))
    par=draw.pack(g,p);base=p['base']
    lib=targets.native
    if tag=='direct74':
        lib=ct.CDLL('./melt/local.so');lib.sample.argtypes=targets.native.sample.argtypes;lib.sample.restype=None
        m=json.load(open('melt/data/frozen.json'));w=np.array(m['models']['local'])
        par=np.r_[par,w[[0,2,4]],-w@m['mu']]
    X=y[:,:,7:].reshape(-1,n*2).copy()
    def grad(lib,trial):
        a=np.empty((len(X),6+2*n))
        lib.sample(2,n,n//2,r,base.ctypes.data,0,len(X),0,0,0,0.,X.ctypes.data,a.ctypes.data,trial,None)
        return a
    t=grad(lib,par.ctypes.data);b=grad(targets.native,None)
    np.testing.assert_allclose(t[:,0],y[:,:,0].ravel(),atol=1e-7,rtol=0)
    K=5e5/n/r**2;U=t[:,6:]-b[:,6:]
    np.testing.assert_allclose(t[:,5],b[:,5]+K*(U*U).sum(1),rtol=0,atol=1.e-6)
    eps=1.e-5;D=eps*np.eye(2*n)
    err=abs((feat(X[0]+D)[:,:,0]-feat(X[0]-D)[:,:,0]).T/(2*eps)-feat(X[:1])[0,:,1:]).max()
    assert err<1.e-5,err
    F=[];Q=[];C=[]
    for pos in range(0,len(X),384):
        z=feat(X[pos:pos+384])
        G=z[:,:,1:]
        F.append(z[:,:,0].copy());Q.append(K*(G@G.transpose(0,2,1)));C.append(K*(G@U[pos:pos+len(z),:,None])[:,:,0])
    np.savez(cache/('four'+tag),f=np.vstack(F),q=np.vstack(Q),c=np.vstack(C),e=y[:,:,5],err=err)
def run(tag):
    if not (cache/('four'+tag+'.npz')).exists():data(tag)
    z=np.load(cache/('four'+tag+'.npz'));f=z['f'];q=z['q'];c=z['c'];e=z['e'].ravel();h=z['e'].shape
    m=len(e)//2;mu=f[:m].mean(0);f-=mu
    v=np.column_stack([np.ones(m),f[:m]])
    y=np.column_stack([np.zeros(m),c[:m]])
    H=(v.T*(e[:m]-e[:m].mean()))@v+v.T@y+y.T@v
    H[1:,1:]+=q[:m].sum(0)
    S=v.T@v
    I=np.eye(10)
    def model(M):
        J=np.zeros((len(M)+1,11));J[0,0]=1;J[1:,1:]=M
        d,V=eigh(J@H@J.T,J@S@J.T)
        return (V[1:,0]@M/V[0,0]),-d[0]
    def tab(w,a):return np.stack([w,a],1).reshape(h[0]//2,h[1],2)
    ref=tab(np.ones(m),e[m:]);res={};tabs={}
    for key,ids in dict(radial=[5],four=[6,7],spin=[5,6,7],geom=[0,1,2],lower=[3,4,8,9],combo=[3,4,8,9,6,7],all=list(range(10))).items():
        w,pred=model(I[ids])
        a=f[m:]@w;b=c[m:]@w;d=np.einsum('i,bij,j->b',w,q[m:],w)
        W=1+2*a+2*a*a
        T=tab(W,W*e[m:]+2*(1+2*a)*b+d*(1+2*a)**2/W)
        tabs[key]=T
        res[key]=dict(gain=pair(ref,T),pred=pred,ess=W.mean()**2/(W*W).mean(),weights=w.tolist())
    res['combo_over_lower']=pair(tabs['lower'],tabs['combo'])
    print(tag,[(k,np.round(z['gain'] if type(z)==dict else z,3)) for k,z in res.items()],flush=True)
    (dest/('four'+tag+'.json')).write_text(json.dumps(dict(err=float(z['err']),mu=mu.tolist(),fits=res),indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:run(tag)
