"""Validate native derivatives and sample the transferred residual itself."""
from transfer import *
class DirectParent(Parent):
    def activate(self,p):
        assert len(p) in [self.base+31,self.base+64]
        return np.ascontiguousarray(p,dtype=float)
def setup(id):
    m=DirectParent(id);q=getj('residuals')['S74' if m.d==2 else 'B90']
    v=np.array(q['coeff']);p=np.r_[m.alt,v[:30],m.n*q['offsetPerParticle'],v[30],0.]
    lib=ct.CDLL('./joint/'+m.key+'.so');lib.sample.argtypes=m.lib.sample.argtypes;lib.sample.restype=None
    return m,p,lib
def run(id,seed):
    m,p,lib=setup(id);v=np.r_[p[-33:-3],p[-2]]
    z=bank('f'+id);x=z[0,:10,7:];a=m.ev(m.alt,x);m.lib=lib
    b=m.ev(p,x);q=v@channel(x,m.d,m.n,False);l=q[:,0]+p[-3]
    log=np.max(abs(b[:,0]-a[:,0]-np.arcsinh(l)));grad=np.max(abs(b[:,3:]-a[:,3:]-q[:,1:]/np.hypot(1.,l[:,None])))
    assert max(log,grad)<1.e-8,(log,grad)
    def trace(t):
        def fd(h):
            w=np.eye(len(x[2]))*h
            f,g=np.split(m.ev(t,np.r_[x[2]+w,x[2]-w]),2)
            return np.r_[(f[:,0]-g[:,0])/(2*h),np.trace(f[:,3:]-g[:,3:])/(2*h)]
        g=m.ev(t,x[2])[0]
        e=abs((4*fd(.00018)-fd(.00036))/3-np.r_[g[3:],g[1]])
        assert e[:-1].max()<2.e-5 and e[-1]*m.K<.001
        return [e[:-1].max(),e[-1]*m.K]
    u=p.copy();u[-1]=.08
    check=dict(log=log,gradient=grad,fd=trace(p),bf=trace(u))
    print(id,check,flush=True);store('native'+id,check)
    y=drawsave(m,p,'direct'+id,seed,[16,640,2800,6])
    alt=p.copy();alt[-2]=0.
    # Reverse comparison on brand-new direct samples. Old energy via direct and smooth IBP.
    a=pair(m,alt,y[:,::2]);out=dict(reverse=a)
    h=5e5/m.n/m.r**2
    x=y[:,:,7:].reshape(-1,m.n*m.d);values=[]
    for i in range(0,len(x),128):
        z0=v@channel(x[i:i+128],m.d,m.n,False)
        t=z0[:,0]+p[-3]
        values.append(np.c_[np.arcsinh(t),h*(z0[:,1:]**2).sum(1)/(1+t*t)])
    l,c=np.concatenate(values).reshape(*y.shape[:2],2).transpose(2,0,1)
    W=np.exp(-2*l);E=y[:,:,5];out['gain']=err(leave(W*(E+c))/leave(W)-leave(E))
    out['ess']=W.mean()**2/(W*W).mean()
    for k in [-.1,.1]:
        t=p.copy();t[-1]=k;out[str(k)]=pair(m,t,y[:,::3])
    print(id,out,flush=True);store('reverse'+id,out)
if __name__=='__main__':
    for id in sys.argv[1:]:run(id,131000000+int(id[1:])*100)
