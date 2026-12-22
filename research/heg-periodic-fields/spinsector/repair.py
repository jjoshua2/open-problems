"""Independent charge and spin pair adjustment on the 108-electron trials."""
from three import *
def refit(key):
    rec=load(key);m=Trial108(rec['tag'],np.array(rec['p']));p=m.p.copy()
    y=bank(key);x=np.ascontiguousarray(y[:,:,7:]);K=5.e5/108/32**2
    e=y[:,:,5];n=e.size;cut=n//2
    cols=np.arange(2,10)
    if p[99]<108:cols=np.r_[cols,cols+9]
    a=np.zeros((n,3,217));F=np.empty((n,len(cols),217))
    for i in range(2,10):
        v=np.zeros_like(p);v[i]=v[i+9]=1.
        tr.slope(108,n,int(p[99]),L.ctypes.data,v.ctypes.data,x.ctypes.data,a.ctypes.data)
        F[:,i-2]=a[:,1]
        if p[99]<108:F[:,i+6]=a[:,2]
    def update(idx):
        f=F[idx];z=f[:,:,0]
        b=(z-z.mean(0)).T@e.ravel()[idx]/len(z)
        g=f[:,:,1:]
        G=K*(g@g.transpose(0,2,1)).mean(0)
        t=-np.linalg.solve(G+.015*np.diag(G.diagonal()),b)
        return t*min(.9,.35/max(1.e-8,np.std(z@t)))
    t=update(slice(0,cut));p[cols]+=t
    ids=np.arange(3);v=m.ev(x[0,ids]);m.p=p
    dz=(m.ev(x[0,ids])-v)[:,np.r_[0,3:219]]
    check=abs(dz-t@F[:3]).max();assert check<1.e-6,check
    m.p=np.array(rec['p'])
    def score(t):
        f=(t@F).reshape(*e.shape,217);f=f[len(y)//2:]
        a=f[:,:,0];w=np.exp(2*(a-a.mean()));d=K*np.sum(f[:,:,1:]**2,axis=2)
        ev=e[len(y)//2:]
        return dict(gain=err(leave(ev)-leave(w*(ev+d))/leave(w)),ess=w.mean()**2/(w*w).mean())
    t2=update(slice(None));p=m.p.copy();p[cols]+=t2
    meta=dict(test=score(t),fit=t,allstep=t2,p=p,fd=check)
    save('tune'+key,meta);print(key,meta['test'],t2,flush=True)
if __name__=='__main__':
    for k in sys.argv[1:]:refit(k)
