"""Split the paired savings separately from the much larger absolute local energy."""
from screen import *
def analyze(tag):
    h=prepare(tag);m=h.m;a=h.a
    z=load('direct'+tag);q=np.array(z['p']);p=np.r_[h.p,0.,0.,0.]
    lib=ct.CDLL('./competition/direct'+m.key+'.so');lib.sample.argtypes=m.lib.sample.argtypes;lib.sample.restype=None;m.lib=lib
    y=bank('direct'+tag);E=y[:,:,5];w=1/(h.c+y[:,:,3]);x=y[:,:,7:].reshape(-1,a.n*a.d)
    u=m.ev(p,x)
    wt=w*np.exp(2*(u[:,0].reshape(E.shape)-y[:,:,0]))
    if a.d==2:
        v=m.ev(q,x);e=E+m.K*((u[:,3:]-v[:,3:])**2).sum(1).reshape(E.shape)
    else:
        e=E-y[:,:,2]-m.K*(u[:,1]+(u[:,3:]**2).sum(1)).reshape(E.shape)
    def take(i,j):
        def est(x,w):
            W=w[i,j];return leave(W*x[i,j])/leave(W)
        return est(e,wt)-est(E,w)
    full=slice(None);k=E.shape[1]//2
    value=err(take(full,full));np.testing.assert_allclose(value,z['ibp' if a.d==2 else 'gain'],atol=1e-6,rtol=0)
    l=take(full,slice(k));r=take(full,slice(k,None))
    ev=err(take(slice(None,None,2),full));od=err(take(slice(1,None,2),full))
    split=dict(full=value,first=err(l),last=err(r),delta=err(l-r),even=ev,odd=od,start=[ev[0]-od[0],np.hypot(ev[1],od[1])])
    print(tag,split,flush=True);save('splits'+tag,split)
if __name__=='__main__':
    for k in ['slopeB90','mixS74','slopeS114']:analyze(k)
