"""Native evaluator and direct/reciprocal comparisons on independent streams."""
from optimize import *
import base
class FitParent(Parent):
    def activate(self,p):
        assert len(p)>=self.base+106 and len(p)==self.base+106+5*round(p[self.base+105])
        return np.ascontiguousarray(p,float)
def pack(a,t,offset,order=0,flow=(0.,2.5,0.,.3)):
    t=np.asarray(t);non=[(k,j) for k,j in a.raw.items() if t[j]!=0.]
    assert len(non)==1 and specs[non[0][0]][3]==0
    k,j=non[0];q=a.F[:,3];u=np.c_[a.F[:,:3],t[a.C[q]],t[a.S[q]]]
    u=u[np.any(u[:,3:]!=0.,axis=1)]
    return np.r_[a.p[:-36],t[:30],offset,t[30],t[j],specs[k][:3],order,flow,len(u),u.ravel()]
def model(a):
    m=FitParent(a.id)
    lib=ct.CDLL('./spinfit/'+m.key+'.so');lib.sample.argtypes=m.lib.sample.argtypes;lib.sample.restype=None;m.lib=lib
    return m
def fdcheck(m,q,x):
    n=m.n*m.d
    def fd(h):
        w=np.eye(n)*h
        f,g=np.split(m.ev(q,np.r_[x+w,x-w]),2)
        return np.r_[(f[:,0]-g[:,0])/(2*h),np.trace(f[:,3:]-g[:,3:])/(2*h)]
    z=m.ev(q,x)[0]
    e=abs((4*fd(.00018)-fd(.00036))/3-np.r_[z[3:],z[1]])
    assert e[:-1].max()<2.e-5 and e[-1]*m.K<.001,(m.name,e[:-1].max(),e[-1]*m.K)
    return dict(fd=e[:-1].max(),trace=e[-1]*m.K)
def propose(a,row):
    return pack(a,row['t'],row['offset'],row.get('order',0))
def check(m,a,p,q,row,y):
    x=y[0,:6,7:];A=m.ev(p,x);Z=m.ev(q,x)
    err_log=abs(A[:,0]-y[0,:6,0]).max()
    err_E=abs(m.evalenergy(p,y[:2,:8])[2]-y[:2,:8,5]).max()
    assert err_log<1.e-7 and err_E<1.e-5 and np.all(A[:,2]==y[0,:6,1])
    f=a.source(x)
    def values(t,c,order):
        z=t@f;v,d,_=gate2(z[:,0]+c,order)
        return np.c_[v,z[:,1:]*d[:,None]]
    ref=values(np.asarray(row['t']),row['offset'],row.get('order',0))-values(a.t,a.offset,0)
    drift=abs((Z-A)[:,np.r_[0,3:3+a.n*a.d]]-ref).max()
    assert drift<1.e-7,drift
    return dict(oldLog=err_log,oldE=err_E,patch=drift,**fdcheck(m,q,x[2]))
def reverse(a,row,z,stride=1):
    # Positive changes only, with the same determinant.
    z=z[:,::stride];x=z[:,:,7:].reshape(-1,a.n*a.d);vals=[]
    for i in range(0,len(x),96):
        F=a.source(x[i:i+96])
        def vg(t,c,order):
            raw=t@F;u,d,_=gate2(raw[:,0]+c,order)
            return u,raw[:,1:]*d[:,None]
        u,g=vg(a.t,a.offset,0);v,h=vg(np.asarray(row['t']),row['offset'],row.get('order',0))
        vals.append(np.c_[2*(u-v),5.e5/a.n/a.r**2*((g-h)**2).sum(1)])
    E=z[:,:,5];l,k=np.concatenate(vals).reshape(*E.shape,2).transpose(2,0,1)
    w=np.exp(l)
    return dict(gain=err(leave(w*(E+k))/leave(w)-leave(E)),ess=w.mean()**2/np.mean(w*w),peak=w.max()/w.mean())
def sample(id,label,row,seed,spec,tag=None):
    a=initcase(id);m=model(a);p=pack(a,a.t,a.offset);q=propose(a,row)
    y=bank(a.tag);tests=check(m,a,p,q,row,y)
    key=label+id if tag is None else tag
    old=base.outdir; base.outdir=root
    try:z=draw(m,q,key,seed,spec)
    finally:base.outdir=old
    rv=reverse(a,row,z);x,u=row['gain'];v,w=rv['gain']
    info=dict(check=tests,row=row,reverse=rv,average=[(x+v)/2,np.hypot(u,w)/2])
    put('verify'+key,info);print(key,info['average'],rv,flush=True)
if __name__=='__main__':
    for id in sys.argv[1:]:
        label='D50' if id=='B90' else 'P30'
        sample(id,label,get('screen'+id)['rows'][label],161000000+int(id[1:])*100,[16,720,3500,6])
