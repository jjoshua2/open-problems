from analyze import leave,jk,estimates
from metrics import *
from sweep import base,targets
native=ct.CDLL('./stiffness/conjugate.so')
native.measure.argtypes=[ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p]
native.measure.restype=None
def kernel(n):
    def poly(r):
        b=base(n,r);rc=b[-1]/r
        u=b[:16].reshape(2,8)*float(r)**np.r_[3,5:12]
        return np.insert(u,1,(3*rc**2*u[:,0]-r*np.array([1/3,1]))/rc**3,axis=1)
    d=(poly(20)/np.sqrt(20)-poly(10)/np.sqrt(10))/(np.sqrt(20)-np.sqrt(10))
    a=poly(10)/np.sqrt(10)-d*np.sqrt(10)
    return np.r_[a.ravel(),d.ravel(),base(n,10)[32:40]/np.sqrt(10),base(n,10)[-1]/10]
def compute(tag):
    x,n,r,e,u=bank(tag);h=e.shape;Y=np.empty((len(x),454));x=np.ascontiguousarray(x)
    p=kernel(n);native.measure(n,len(x),x.ctypes.data,p.ctypes.data,Y.ctypes.data)
    Z=Y[:,:2]
    def score(s):
        a=base(n,s);T=np.empty((12,6+n*2))
        targets.native.sample(2,n,n//2,s,a.ctypes.data,0,len(T),0,0,0,0.,x.ctypes.data,T.ctypes.data,None,None)
        return T[:,0]-Z[:len(T)]@[np.sqrt(s),s]
    err=float(np.max(abs(score(20)-score(40))))
    assert err<1.e-7,err
    g=np.mgrid[-15:16,-15:16].reshape(2,-1).T;cnt=np.bincount((g*g).sum(1))[:226]/2;cnt[0]=0
    sel=np.flatnonzero(cnt)
    F=Y[:,2:].reshape(len(x),226,2)[:,sel,:]/cnt[sel][None,:,None]
    q=np.sqrt(4*np.pi*sel/n)
    def band(a,b,kind=0):
        ix=(q>=a)&(q<b)
        return F[:,ix,kind]@(cnt[sel[ix]]/cnt[sel[ix]].sum())
    w=np.load(cache/('ring'+tag+'.npy')).reshape(len(x),2,9)
    values=np.column_stack([w[:,:,0],w[:,:,1]-w[:,:,2],F[:,0,0],band(1.,1.8),band(2.5,3.3),band(3.5,4.1,1),band(1.,1.8,1),band(2.5,3.3,1)])
    names=['gap','S1','inner','outer','bragg','chargeLow','chargeHigh','transfer']
    prob={};pairs={}
    for t in [20,25,30,34,37,40]:
        v=2*(Z-Z.mean(0))@[np.sqrt(t)-np.sqrt(r),t-r]
        W=np.exp(v-v.max())
        a=leave((W[:,None]*values).reshape(*h,-1).mean(1))/leave(W.reshape(*h).mean(1))[:,None]
        dp=(a[:,2:4]/a[:,:2])@[-1.,1.]
        val=np.column_stack([dp,a[:,4:],a[:,5]-a[:,6]])
        pairs[t]=val[:,[0,-1]]
        prob[t]=dict(ess=W.mean()**2/(W@W/len(W)),peak=W.max()/W.mean(),**dict(zip(names,estimates(val))))
    d=Z[:,0]/np.sqrt(r)+2*Z[:,1]
    def cross(f):
        return leave((d*f).reshape(h).mean(1))-leave(d.reshape(h).mean(1))*leave(f.reshape(h).mean(1))
    m=cross(values[:,5]-values[:,6])
    s=F.reshape(*h,len(sel),2).mean(1)
    val=dict(logError=err,source=r,n=n,grid=q.tolist(),spin=estimates(leave(s[:,:,0])),charge=estimates(leave(s[:,:,1])),
          reweighted=prob,derivative=jk(m))
    if 34<=r<=40:
        val['midpoint']=estimates(pairs[37]-(pairs[34]+pairs[40])*.5)
    print(tag,'gap',np.round(prob[r]['gap'],5),'inner/outer',np.round([prob[r]['inner'][0],prob[r]['outer'][0],prob[r]['bragg'][0]],5),'deriv',np.round(jk(m),5),flush=True)
    (out/('transfer'+tag+'.json')).write_text(json.dumps(val,indent=1))
if __name__=='__main__':
    for t in sys.argv[1:]:compute(t)
