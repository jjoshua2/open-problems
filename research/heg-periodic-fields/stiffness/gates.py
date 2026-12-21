"""Log continuation derivatives in one polynomial pass, with actual energy and compression checks."""
from metrics import *
from solve import unpack,diff
from fractions import Fraction
from math import comb
def coeff(m):return Fraction(comb(2*m,m),4**m)-Fraction(1,2*m+1)
def gate(v,k):
    if k=='linear':return v,np.ones_like(v),np.zeros_like(v)
    h=1/np.hypot(1,v);u=v*h;x=u*u
    y=0.;d=0.;b=float((2*k+1)*coeff(k))
    for j in range(k,0,-1):
        y=(y+float(coeff(j)))*x
        d=(d+float(Fraction(comb(2*j,j),4**j)))*x
    return np.arcsinh(v)+u*y,h*(1+d-b*x**(k+1)),-u*x**k*h*h*(1+(2*k+3)*b*h*h)
orders=[0,1,2,3,5,8,'linear']
def fixed(tag):
    train='qdraw' if tag in ['qdraw','tcsQ'] else 'direct74'
    z=json.load(open('shells/data/'+train+'.json'));p=z['model']['all']
    f,c,q,e,wt=unpack(tag)
    u=np.zeros(26);u[p['ids']]=p['coef'];v=(f-z['mu'])@u
    old=np.zeros_like(u);prior=np.zeros_like(v);dp=np.zeros_like(v)
    if tag=='star74':
        old=u;prior,dp,_=gate(v,1)
    if tag=='compact74':
        p0=json.load(open('order/data/compact.json'));old[:2]=p0['weight']
        x=(f[:,:2]-p0['mu'])@old[:2]
        W=1+2*x+2*x*x;prior=.5*np.log(W);dp=(1+2*x)/W
    tables={};ess={}
    for k in orders:
        y,d,_=gate(v,k)
        w=wt*np.exp(2*(y-prior))
        grad=d[:,None]*u-dp[:,None]*old
        t=e.ravel()+2*(c*grad).sum(1)+((q@grad[:,:,None])[:,:,0]*grad).sum(1)
        T=np.stack([w,w*t],1).reshape(*e.shape,2)
        if tag==train:T=T[len(e)//2:]
        tables[k]=T;ess[k]=T[:,:,0].mean()**2/(T[:,:,0]**2).mean()
    gains={str(k):dict(gain=diff(tables[1],tables[k]),ess=ess[k]) for k in orders}
    print(tag,np.round([gains[str(k)]['gain'] for k in orders],6).tolist(),flush=True)
    return gains
def compression():
    from sweep import targets
    import draw
    from types import SimpleNamespace
    n=74;r=30;L=np.sqrt(n*np.pi);p=draw.weights2(n,r)
    par=draw.pack(SimpleNamespace(n=n,u=n//2,d=2,r=r,L=L),p)
    z=json.load(open('melt/data/frozen.json'));s=np.array(z['models']['local'])
    par=np.r_[par,s[[0,2,4]],-s@z['mu']]
    lib=ct.CDLL('./melt/local.so');lib.sample.argtypes=targets.native.sample.argtypes;lib.sample.restype=None
    model=json.load(open('shells/data/draw.json'))
    def values(x):
        y=np.empty((len(x),6+2*n))
        lib.sample(2,n,n//2,r,p['base'].ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,y.ctypes.data,par.ctypes.data,None)
        f=np.column_stack([feat(x,2,w)[:,:,0] for w in (old,narrow(2))])
        v=(f-model['mu'])@model['weight']
        return np.stack([y[:,0]]+[y[:,0]+gate(v,k)[0] for k in orders],1)
    x=np.random.default_rng(74850001).uniform(-L/2,L/2,(1024,n*2))
    init=values(x);results={}
    for a in [.14,.50,.85]:
        b=2*(values(a*x)-init)+n*2*np.log(a)
        results[str(a)]={str(k):dict(worst=q.max(),positive=int((q>0).sum()),added=int(((q>0)&(b[:,0]<=0)).sum()),removed=int(((q<=0)&(b[:,0]>0)).sum())) for k,q in zip(['local']+orders,b.T)}
    return results
def check():
    a=np.r_[np.linspace(-7,7,5000),0.,np.geomspace(1.e-5,1.e5,500)]
    data={}
    for k in [0,1,2,3,4,5,6,7,8]:
        h=1.e-5*np.hypot(1,a)
        y,d,b=gate(a,k)
        dp=(gate(a+h,k)[0]-gate(a-h,k)[0])/(2*h)
        bp=(gate(a+h,k)[1]-gate(a-h,k)[1])/(2*h)
        err=max(abs(dp-d).max(),abs(bp-b).max())
        assert err<1.e-8 and np.max(d)<=1+1.e-13 and np.min(d)>0 and np.max(b*a)<1.e-12
        data[k]=dict(coeff=str(coeff(k)),offset=float(sum(coeff(m) for m in range(1,k+1))),value=float(gate(1.,k)[0]),error=err)
    return data
if __name__=='__main__':
    a=dict(analytic=check(),energy={t:fixed(t) for t in ['direct74','star74','compact74','qdraw','tcsQ']},compression=compression())
    (out/'gates.json').write_text(json.dumps(a,indent=1))
