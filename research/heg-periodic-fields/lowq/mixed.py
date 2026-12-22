from fixed_runs import *
import inspect,guide_transfer as gt
def build():gt.build(mixed=True)
def assemble(a,row):
    p=par(a,row);return np.r_[p,[row['t'][a.idx[l]] for l in ['G','R','P30','GR','GP','RP']]]
def test(id,key,seed,spec,newrow=None):
    a=setup_case(id);m=model(a);row=read('fit'+id)[key] if newrow is None else newrow;p=assemble(a,row)
    tag='profileB90' if a.d==3 else 'P30'+id
    mu=get(tag)['stats']['T'][0];c=mu*.2
    lib=ct.CDLL('./lowq/mix'+m.key+'.so');lib.sample.argtypes=m.lib.sample.argtypes;lib.sample.restype=None
    x=bank(tag)[0,:5,7:];p0=np.array(get(tag)['params']);base=m.ev(p0,x)
    m.lib=lib;m.activate=lambda p:np.ascontiguousarray(np.r_[p,c,mu],float)
    check=fdcheck(m,p,x[0]);z=m.ev(p,x)
    src=a.source(x)
    def layer(f,t):
        u=np.asarray(t)@src;v,d,_=gate2(u[:,0]+f,0);return np.c_[v,d[:,None]*u[:,1:]]
    old=get('verify'+tag)['row']
    err0=abs((z-base)[:,np.r_[0,3:3+a.n*a.d]]-layer(row['offset'],row['t'])+layer(old['offset'],a.convert(old['t']))).max()
    assert err0<1.e-7,err0
    print('check',id,key,check,err0,flush=True)
    y=m.draw(p,seed,*spec);w=1/(c+y[:,:,3]);w/=w.mean()
    def jack(v):return err(leave(w*v)/leave(w))
    def mean(e,w):return (w*e).mean(1)/w.mean(1)
    def splitz(t):return t.mean()/t.std(ddof=1)*np.sqrt(len(t))
    e=y[:,:,5];x=mean(e,w);l=e.shape[1]//2
    meta=dict(seed=seed,spec=spec,c=c,mu=mu,acceptance=y[:,-1,6].mean(),E=jack(e),balance=jack(y[:,:,2]-y[:,:,3]),T=jack(y[:,:,2]),
            ess=1/(w*w).mean(),groups=splitz(x[::2]-x[1::2]),time=splitz(mean(e[:,:l],w[:,:l])-mean(e[:,l:],w[:,l:])),
            fd=check,loggrad=err0,peak=y[:,:,3].max())
    print(id,key,meta,flush=True)
    label=('mix' if newrow is None else 'slope')+id;write(label,dict(**meta,params=p,key=key));np.save(cache/label,y)
if __name__=='__main__':
    build()
    for j,id in enumerate(['S74','S114','B90']):test(id,'coupled' if id=='B90' else 'big',187000000+1000*j,[16,800,4200,6])
