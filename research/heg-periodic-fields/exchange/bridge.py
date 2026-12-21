"""Overlap and residual matrix element with normalized, bidirectional bridges."""
from common import *
from scipy.special import expit
from scipy.optimize import brentq
def side(a,b):
    s,p=a;t,q=b
    y=bank(s)
    shape=y.shape[:2];x=y[:,:,7:].reshape(-1,s.h)
    w=s.evaluate(p,x[:5])[0]
    np.testing.assert_allclose(w[:,0],y[0,:5,0],atol=1e-7,rtol=0)
    sign=w[0,2]/y[0,0,1]
    assert np.all(w[:,2]==sign*y[0,:5,1])
    v=t.evaluate(q,x)[0]
    f=(v[:,0].reshape(shape)-y[:,:,0])
    v0=y[:,:,4]-5e5/(s.n*s.r**2)*(v[:,1]+np.sum(v[:,3:]**2,axis=1)).reshape(shape)
    return f,sign*y[:,:,1]*v[:,2].reshape(shape),y[:,:,5],v0
def estimate(a,b):
    f,g=a[0],b[0]
    def get(w1,w2):
        def mean(z,w):return z.mean() if w is None else (z.mean(1)@w)
        def root(x):return mean(expit(2*(f-x)),w1)-mean(expit(2*(g+x)),w2)
        c=brentq(root,-5000,5000)
        overlap=mean(expit(2*(f-c)),w1)*2
        ea=mean(a[2],w1);eb=mean(b[2],w2)
        def calc(arr,t,w):
            h=np.exp(-abs(arr[0]-t));r=h/(1+h*h);v=r*arr[1]
            return np.array([mean(r,w),mean(v,w),mean(v*((arr[2]+arr[3]-ea-eb)*.5),w)])
        ab,s,h=calc(a,c,w1)+calc(b,-c,w2)
        gap=eb-ea;split=np.sqrt(h*h+(gap/2)**2*(1-s*s))
        gain=(s*h+split)/(1-s*s)-abs(gap)/2
        return np.array([c,overlap,ab,s,h,gap,gain])
    w=get(None,None);err2=w*0
    for k,y in enumerate([a,b]):
        n=len(y[0]);blocks=(1.-np.eye(n))/(n-1)
        res=np.array([get(i,None) if k==0 else get(None,i) for i in blocks])
        err2+=res.var(0)*(n-1)
    l=np.r_[(f-w[0]).ravel(),(g+w[0]).ravel()]
    z=expit(2*l)
    ans={k:v.tolist() for k,v in zip(['logNorm','bridge','absolute','overlap','coupling','gap','lowering'],np.stack([w,np.sqrt(err2)],1))}
    ans.update(overlapCount=int((abs(l)<1).sum()),effective=(z.sum()**2/(z@z)),maxLogA=float(f.max()-w[0]),maxLogB=float(g.max()+w[0]))
    return ans
def bare(a,b):
    s,p=a;t,q=b
    def overlap(s,p,t,q):
        d=s.d;n=s.n;L=s.L;z=s.x[:,None]-t.x
        T=np.zeros((n,n));a=p[0];b=q[0]
        for v in product(range(-2,3),repeat=d):
            T+=(-1 if d==2 and v[0]%2 else 1)*np.exp(-.5*a*b/(a+b)*np.sum((z-np.array(v)@L)**2,-1))
        T*=(2*np.sqrt(a*b)/(a+b))**(d/2)
        return np.prod([np.linalg.det(T[:n//2,:n//2]),np.linalg.det(T[n//2:,n//2:])])
    return overlap(s,p,t,q)/np.sqrt(overlap(s,p,s,p)*overlap(t,q,t,q))
def main(d,r,name1,name2):
    a,b=[get_model(d,r,k) for k in (name1,name2)]
    c=estimate(side(a,b),side(b,a));c['gaussian']=bare(a,b)
    tag=a[0].tag+'_'+name2
    dump(tag,c);print(tag,*(np.round(c[k],7).tolist() for k in ('absolute','overlap','coupling','lowering')),round(c['effective'],2),c['overlapCount'],round(c['gaussian'],7),flush=True)
if __name__=='__main__':
    for item in sys.argv[1:]:
        d,r,n,m=item.split('_');main(int(d),int(r),n,m)
