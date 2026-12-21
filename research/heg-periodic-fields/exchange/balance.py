"""Divergence check using only the smooth amplitude part on corrected chains."""
from directrun import *
def check(key):
    rec=read(key);tag=rec['tag'];y,d,n,t,r=info(tag);p=np.array(rec['patch'])
    _,_,parent,_=system(tag,np.r_[np.zeros(21),1.,1.])
    a=np.load(cache/(key+'.npy'),mmap_mode='r')
    x=a[:,:,7:].reshape(-1,d*n)
    K=5e5/(n*r*r);v=[]
    for i in range(0,len(x),192):
        z=x[i:i+192];b=parent(z)
        m=p[:20]@calc(z,d,n,t)[:,np.r_[0:10,20:30]]
        u=(m[:,0]+p[20])/p[21];w=u/np.hypot(1,u)
        log=p[21]*(np.arcsinh(u)+w**3/6+.175*w**5*(p[-1]>=2))
        np.testing.assert_allclose(log+b[:,0],a[:,:,0].ravel()[i:i+len(z)],atol=1e-6,rtol=0)
        slope=(1+.5*w*w/(1+u*u)+.875*w**4/(1+u*u)*(p[-1]>=2))/np.hypot(1,u)
        v.append(K*((m[:,1:]**2).sum(1)*slope**2-b[:,1]-(b[:,3:]**2).sum(1)))
    diff=np.concatenate(v).reshape(a.shape[:2])-a[:,:,2]
    result=dict(delta=stat(diff),ibp=stat(a[:,:,5]+diff),direct=stat(a[:,:,5]))
    print(key,result,flush=True)
    dump('balance'+key,result)
if __name__=='__main__':
    for tag in sys.argv[1:]:check(tag)
