from validate import *
from pairtest import kspace
import pade
def runex(n,spec):
    id='S'+str(n);m,p,q=prepare(id,'P25');lib=ct.CDLL('./spectra/extrasquare.so')
    lib.sample.argtypes=m.lib.sample.argtypes;lib.sample.restype=None;m.lib=lib
    h=readout('models'+id)['models']['all'];t=np.array(h['t'])
    q[-36:-3]=np.r_[t[:30],h['offset'],t[30:32]]
    y=bank('direct'+id);x=y[0,:5,7:]
    src,_,_=kspace(n);u=t@src(x,2,n,False);v=u[:,0]+h['offset']
    a=m.ev(p,x);b=m.ev(q,x);diff=abs(b[:,3:]-a[:,3:]-u[:,1:]/np.hypot(1.,v[:,None])).max()
    log=abs(b[:,0]-a[:,0]-np.arcsinh(v)).max();assert max(diff,log)<1.e-8
    def fd(eps):
        w=np.eye(n*2)*eps
        f,g=np.split(m.ev(q,np.r_[x[2]+w,x[2]-w]),2)
        return np.r_[(f[:,0]-g[:,0])/(2*eps),np.trace(f[:,3:]-g[:,3:])/(2*eps)]
    e=abs((4*fd(.00018)-fd(.00036))/3-np.r_[b[2,3:],b[2,1]])
    assert e[:-1].max()<2.e-5 and e[-1]*m.K<.001
    out=dict(log=log,gradient=diff,fd=e[:-1].max(),trace=e[-1]*m.K)
    print(id,out,flush=True)
    z=draw(m,q,'extended'+id,159000000+100*n,spec)
    f=pade.make_extended(n);sl=np.array([f(30*r.reshape(n,2)) for r in z[1,:8,7:]])
    assert np.all(sl[:,0]==z[1,:8,1]);out['portable']=abs(sl[:,1]-z[1,:8,0]).max();assert out['portable']<1.e-7
    x=z[:,::2,7:].reshape(-1,n*2);vals=[]
    for i in range(0,len(x),80):
        u=t@src(x[i:i+80],2,n,False);v=u[:,0]+h['offset']
        vals.append(np.c_[np.arcsinh(v),m.K*(u[:,1:]**2).sum(1)/(1+v*v)])
    E=z[:,::2,5];l,g=np.concatenate(vals).reshape(*E.shape,2).transpose(2,0,1);W=np.exp(-2*l)
    out['reverse']=dict(gain=err(leave(W*(E+g))/leave(W)-leave(E)),ess=W.mean()**2/np.mean(W*W),peak=W.max()/W.mean())
    save('extcheck'+id,out);print(id,out,flush=True)
if __name__=='__main__':
    for n in sys.argv[1:]:runex(int(n),[16,640,3200,6])
