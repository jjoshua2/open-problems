"""Frozen P25 from 74 applied to both squares, independent chains. Dsoft on 3D combination."""
from scan import *
class Tested(Parent):
    def activate(self,p):
        assert len(p)==self.base+100
        return np.ascontiguousarray(p,float)
def prepare(id,name):
    m=Tested(id);_,p,_=setup(id)
    src='directS74' if m.d==2 else 'combo0'
    if m.d==3:p[-1]=-.5
    lib=ct.CDLL('./spectra/'+m.key+'.so');lib.sample.argtypes=m.lib.sample.argtypes;lib.sample.restype=None;m.lib=lib
    z=readout('scan'+src);v=np.array(z['models'][name]['step'])
    off=-np.array(z['c'])[np.r_[:31,31+list(shapes).index(name)]]@v
    q=np.r_[p,v[:30],off*m.n/(74 if m.d==2 else 54),v[30:],shapes[name][:3]]
    p=q.copy();p[-4]=0.
    return m,p,q
def kernel(x,m,q):
    v=np.r_[q[-36:-6],q[-5:-3]]
    a=channel(x,m.d,m.n,False);b=radial(x,m.d,m.n,np.r_[q[-3:],0])
    z=v@np.concatenate([a,b],1);z[:,0]+=q[-6]
    return z
def check(m,p,q,y):
    x=y[0,:8,7:];a=m.ev(p,x);b=m.ev(q,x);z=kernel(x,m,q)
    np.testing.assert_allclose(a[:,0],y[0,:8,0],rtol=0,atol=2.e-7)
    u=z[:,0];log=abs(b[:,0]-a[:,0]-np.arcsinh(u)).max();grad=abs(b[:,3:]-a[:,3:]-z[:,1:]/np.hypot(1.,u[:,None])).max()
    assert log<1.e-8 and grad<1.e-8
    def fd(h):
        w=np.eye(len(x[2]))*h
        f,g=np.split(m.ev(q,np.r_[x[2]+w,x[2]-w]),2)
        return np.r_[(f[:,0]-g[:,0])/(2*h),np.trace(f[:,3:]-g[:,3:])/(2*h)]
    e=abs((4*fd(.00018)-fd(.00036))/3-np.r_[b[2,3:],b[2,1]])
    assert e[:-1].max()<2.e-5 and e[-1]*m.K<.001
    return dict(log=log,grad=grad,fd=e[:-1].max(),trace=e[-1]*m.K)
def ibp(m,q,y,sign):
    x=y[:,:,7:].reshape(-1,m.n*m.d);vals=[]
    for i in range(0,len(x),96):
        z=kernel(x[i:i+96],m,q);v=z[:,0]
        vals.append(np.c_[np.arcsinh(v),m.K*(z[:,1:]**2).sum(1)/(1+v*v),v])
    l,c,v=np.concatenate(vals).reshape(*y.shape[:2],3).transpose(2,0,1)
    W=np.exp(sign*2*l);E=y[:,:,5];gain=sign*(leave(E)-leave(W*(E+c))/leave(W))
    return dict(gain=err(gain),ess=W.mean()**2/(W*W).mean(),peak=W.max()/W.mean(),mean=v.mean(),std=v.std())
def runp(id,name,seed,spec=(16,640,2900,6),repeat=''):
    m,p,q=prepare(id,name);tag=name+id+repeat
    y=bank('combo1' if id=='B90' else 'direct'+id)
    out=check(m,p,q,y);print(id,out,flush=True)
    if id=='S74':y=y[8:]
    out['forward']=ibp(m,q,y,1)
    z=draw(m,q,tag,seed,list(spec));out['reverse']=ibp(m,q,z,-1)
    a,b=np.array(out['forward']['gain']),np.array(out['reverse']['gain'])
    out['average']=[(a[0]+b[0])/2,np.hypot(a[1],b[1])/2]
    print(id,out,flush=True);save('verify'+tag,out)
if __name__=='__main__':
    for id in sys.argv[1:]:runp(id,'P25' if id!='B90' else 'Dsoft',152000000+int(id[1:])*100)
