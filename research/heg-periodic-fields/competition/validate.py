"""Fresh guide on frozen candidates. Paired reverse estimates use the parent's signed local energy,
and a separate lower variance IBP estimate if only the positive part changed."""
from screen import *
import mixed
def run(tag,seed,spec):
    h=prepare(tag);m=h.m;a=h.a
    parent=np.r_[h.p,0.,0.,0.]
    key='joint' if a.d==3 else 'cage'
    s=load('project'+tag)['assess'][key]
    step=np.array(s['step']);t=h.t+step;co=np.zeros(a.size);co[h.ix]=t[:-4]
    off=h.offset+s['offset']
    p=np.r_[mixed.assemble(a,dict(t=co,offset=off,shape='P30')),step[-4:-1]]
    p[h.i:h.i+3]=s['node'] if a.d==3 else 0.
    if key=='cage':assert np.array_equal(p[h.i:h.i+3],np.zeros(3))
    lib=ct.CDLL('./competition/direct'+m.key+'.so')
    lib.sample.argtypes=m.lib.sample.argtypes;lib.sample.restype=None;m.lib=lib
    x=bank(tag)[0,:4,7:]
    check=fdcheck(m,p,x[1])
    z=m.ev(parent,x)
    q=p.copy();q[h.i:h.i+3]=0.
    F=h.source(x)
    def layer(t,c):
        f=t@F;g,d,_=gate2(f[:,0]+c,0);return np.c_[g,d[:,None]*f[:,1:]]
    drift=abs((m.ev(q,x)-z)[:,np.r_[0,3:3+a.n*a.d]]-layer(t,off)+layer(h.t,h.offset)).max()
    assert drift<1.e-7 and abs(z[:,0]-bank(tag)[0,:4,0]).max()<1.e-7
    print(tag,check,drift,flush=True)
    y=m.draw(p,seed,*spec);w=1/(h.c+y[:,:,3]);w/=w.mean()
    def jack(v,t=w):return leave(t*v)/leave(t)
    def mean(v,t):return (v*t).mean(1)/t.mean(1)
    def score(x):return x.mean()/x.std(ddof=1)*np.sqrt(len(x))
    e=y[:,:,5];E=jack(e);xx=mean(e,w);k=e.shape[1]//2
    log,sg,E0=m.evalenergy(parent,y)
    wt=w*np.exp(2*(log-y[:,:,0]))
    delta=jack(E0,wt)-E
    if key=='cage':assert (sg*y[:,:,1]>0).all() and wt.mean()**2/(wt*wt).mean()>.5
    meta=dict(tag=tag,key=key,seed=seed,spec=spec,c=h.c,mu=read(tag)['mu'],acceptance=y[:,-1,6].mean(),E=err(E),
              balance=err(jack(y[:,:,2]-y[:,:,3])),T=err(jack(y[:,:,2])),ess=1/(w*w).mean(),groups=score(xx[::2]-xx[1::2]),
              time=score(mean(e[:,:k],w[:,:k])-mean(e[:,k:],w[:,k:])),fd=check,drift=drift,peak=y[:,:,3].max(),
              gain=err(delta),sign=(sg*y[:,:,1]<0).mean(),overlap=wt.mean()**2/(wt*wt).mean())
    if key=='cage':
        g=m.ev(parent,y[:,:,7:].reshape(-1,a.d*a.n))[:,3:]-m.ev(p,y[:,:,7:].reshape(-1,a.d*a.n))[:,3:]
        meta['ibp']=err(jack(e+m.K*(g*g).sum(1).reshape(e.shape),wt)-E)
    print(tag,meta,flush=True)
    save('direct'+tag,dict(**meta,p=p));np.save(cache/('direct'+tag),y)
if __name__=='__main__':
    for k in sys.argv[1:]:
        run(k,209000000+{'mixS74':7400,'slopeS114':11400,'slopeB90':5400}[k],[12,544,3400,6])
