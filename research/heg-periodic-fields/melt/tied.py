"""Rounded two-channel formula. Transfer as a tangent direction, testing both fixed and adjusted strength."""
from bonds import *
import draw
def run(item):
    n,r=map(int,item.split('_'))
    y=np.load(cache/(('hold' if item=='74_30' else 'panel')+item+'.npy'))[:,::2]
    p=draw.weights2(n,r);g=SimpleNamespace(n=n,u=n//2,d=2,r=r,L=np.sqrt(n*np.pi))
    b=p['base'];par=draw.pack(g,p)
    X=y[:,:,7:].reshape(-1,n,2).copy()
    def grad(t):
        z=np.empty((len(X),6+2*n))
        targets.native.sample(2,n,n//2,r,b.ctypes.data,0,len(X),0,0,0,0.,X.ctypes.data,z.ctypes.data,t,None)
        return z
    T=grad(par.ctypes.data);U=T[:,6:]-grad(None)[:,6:]
    K=5e5/n/r**2
    v=[];h=[]
    for i in range(0,len(X),96):
        F,G,_=features(X[i:i+96])
        v.append((-F[:,0]+F[:,2]/3)*n/74)
        h.append((-G[:,0]+G[:,2]/3)*n/74)
    V=np.concatenate(v);H=np.vstack(h)
    q=K*(H*H).sum(1);c=K*(H*U).sum(1);e=T[:,5]
    m=len(V)//2
    V-=V[:m].mean()
    a=V[:m];E=e[:m]-e[:m].mean()
    b=(a*E+c[:m]).mean();s=(a*a).mean()
    d=(a*a*E+q[:m]+2*a*c[:m]).mean()
    ans={}
    def tab(w,z):return np.stack([w[m:],z[m:]],1).reshape(len(y)//2,-1,2)
    ref=tab(e*0+1,e)
    for name,t in [('fixed',1.),('ray',-2*b/(d+np.hypot(d,2*b*np.sqrt(s))))]:
        z=V*t;w=1+2*z+2*z*z
        target=tab(w,w*e+2*(1+2*z)*t*c+(1+2*z)**2/w*t*t*q)
        ans[name]=dict(t=t,gain=pair(ref,target),ess=w[m:].mean()**2/(w[m:]**2).mean())
    print(item,ans,flush=True)
    (rootm/('tied'+item+'.json')).write_text(json.dumps(ans,indent=1))
if __name__=='__main__':
    for item in sys.argv[1:]:run(item)
