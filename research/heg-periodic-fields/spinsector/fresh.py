"""Frozen trial, fresh guide, reverse IBP against identical nodes."""
from bankprep import *
import mixed
def run(tag):
    h=get(tag);m=h.m;a=h.a;is3=a.d==3
    s=files.load('scalar'+tag)['models']['P2' if is3 else 'G15']
    step=np.array(s['step']);co=np.zeros(a.size);co[h.ix]=h.t[:-4]+step[:-18]
    off=h.offset+s['offset']
    parent=np.array(load(tag)['p']) if is3 else np.r_[h.p,0.,0.,0.]
    p=np.r_[mixed.assemble(a,dict(t=co,offset=off,shape='P30')),step[-12:-9] if is3 else step[-3:]]
    p[h.i:h.i+3]=parent[h.i:h.i+3]
    def setlib(name):
        lib=ct.CDLL('./'+name+m.key+'.so')
        lib.sample.argtypes=m.lib.sample.argtypes;lib.sample.restype=None;m.lib=lib
    setlib('competition/direct' if is3 else 'spinsector/wide')
    x=bank(tag)[0,:4,7:]
    check=fdcheck(m,p,x[1]);z=m.ev(parent,x)
    f=np.empty((len(x),18,x.shape[1]+1))
    fx=np.ascontiguousarray(x);fnW(a.n,a.d,len(x),a.k,fx.ctypes.data,f.ctypes.data)
    f=np.concatenate([h.source(x)[:,:-4],f],1)
    def layer(t,c):
        a=t@f;g,d,_=gate2(a[:,0]+c,0);return np.c_[g,d[:,None]*a[:,1:]]
    t=np.r_[h.t[:-4],np.zeros(18)]
    drift=abs((m.ev(p,x)-z)[:,np.r_[0,3:3+a.n*a.d]]-layer(t+step,off)+layer(t,h.offset)).max()
    assert drift<1.e-7 and abs(z[:,0]-bank(tag)[0,:4,0]).max()<1.e-7,drift
    print(tag,check,drift,flush=True)
    seed=248000000+100*a.n;spec=[12,464,2750,6]
    y=m.draw(p,seed,*spec);w=1/(h.c+y[:,:,3]);w/=w.mean()
    def jack(v,t=w):return leave(t*v)/leave(t)
    def mean(v,t):return (v*t).mean(1)/t.mean(1)
    def score(x):return x.mean()/x.std(ddof=1)*np.sqrt(len(x))
    e=y[:,:,5];E=jack(e);xx=mean(e,w);k=e.shape[1]//2
    x=y[:,:,7:].reshape(-1,a.d*a.n);new=m.ev(p,x)
    def reverse(v):
        old=m.ev(v,x);g=old[:,3:]-new[:,3:];wt=w*np.exp(2*(old[:,0]-new[:,0]).reshape(e.shape))
        assert (old[:,2]*new[:,2]>0).all()
        return dict(gain=err(jack(e+m.K*(g*g).sum(1).reshape(e.shape),wt)-E),ess=wt.mean()**2/(wt*wt).mean())
    meta=dict(tag=tag,seed=seed,spec=spec,c=h.c,acceptance=y[:,-1,6].mean(),E=err(E),
              balance=err(jack(y[:,:,2]-y[:,:,3])),T=err(jack(y[:,:,2])),ess=1/(w*w).mean(),groups=score(xx[::2]-xx[1::2]),
              time=score(mean(e[:,:k],w[:,:k])-mean(e[:,k:],w[:,k:])),fd=check,drift=drift,peak=y[:,:,3].max(),
              parent=reverse(parent))
    if not is3:
        setlib('competition/direct')
        meta['P2']=reverse(np.array(load('direct'+tag)['p']))
    print(tag,meta,flush=True)
    files.save('fresh'+tag,dict(**meta,p=p));np.save(cache/('fresh'+tag),y)
if __name__=='__main__':
    for k in sys.argv[1:]:run(k)
