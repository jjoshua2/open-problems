"""Extrapolate the implicit derivative from one small cell, followed by fresh walks centered at the prediction."""
from beyond import *
def run(n,r):
    source=json.loads((dest/'implicit.json').read_text())['bare26_30']
    scale=2*np.sqrt(30)*(np.sqrt(r)-np.sqrt(30))
    t=source['t'][0]+scale*source['slope'][0]
    h=(20,896);x=np.empty((*h,7+2*n));seed=23000000+1000*n+r
    step=.21*(30/r)**.25*(14/n)**.15
    b=params(n,r,t)
    targets.native.sample(2,n,n//2,r,b.ctypes.data,seed,h[0],3200,h[1],6,step,None,x.ctypes.data,None,None)
    y=np.ascontiguousarray(x[:,:,7:].reshape(-1,2*n))
    a=np.empty((len(y),1+2*n))
    lib.basis(n,len(y),pt.C,y.ctypes.data,pt.W.ctypes.data,a.ctypes.data)
    F=a[:,0].reshape(h);Q=(5.e5/n/r**2*np.sum(a[:,1:]**2,1)).reshape(h);E=x[:,:,5]
    d=estimate(E,F,Q,r=20);del d['linear'],d['bounded']
    u=d['root']
    def score(q):return tilted(E,F-F.mean(),Q,np.zeros(h),q-t)
    v=dict(t=t,seed=seed,h=h,r=r,n=n,energy=descr(E),logrh=rh(x[:,:,0]),accept=x[:,-1,6].mean(),
           optimum=[u[0]+t,u[1]],local=d,linear=score(prediction(r,'L')),bounded=score(prediction(r,'B')),parent=score(0.))
    print(n,r,t,v['optimum'],v['local']['atRoot'],v['logrh'],flush=True)
    np.save(cache/('forecast%d_%d'%(n,r)),x)
    (dest/('predict%d_%d.json'%(n,r))).write_text(json.dumps(v,indent=1))
if __name__=='__main__':
    for t in sys.argv[1:]:run(*map(int,t.split('_')))
