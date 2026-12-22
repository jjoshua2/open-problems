"""Compile either dimension using the same Metropolis rule. Guide constants read from two extra input slots."""
from run import *
import guide,inspect
dst=Path('lowq/data')
def write(key,z):
    (dst/(key+'.json')).write_text(json.dumps(z,indent=1,allow_nan=False,default=lambda x:x.tolist())+'\n')
def build(mixed=False):
    code=inspect.getsource(guide.compile_guide)
    code='\n'.join(l for l in code.splitlines() if not l.strip().startswith('code=code.replace("make('))
    code=code.replace('spinfit/guide{name}.so','lowq/guide{name}.so').replace('auto T=[&]', '''const double *param=add+129+5*int(add[128]);
 const double gc=param[0],gt=param[1];
 auto T=[&]''').replace('2850./(500.+t)','(gc+gt)/(gc+t)').replace('log((500+Tq)/(500+Tg))','log((gc+Tq)/(gc+Tg))')
    code=code.replace("def compile_guide():","def extended():")
    if mixed:
        code=code.replace('add+129+5*','add+135+5*').replace('lowq/guide{name}', 'lowq/mix{name}')
        ix=code.index("s=s.replace('double l=eval")
        code=code[:ix]+"""a=s.index(' v+=p[31]*t6field');b=s.index(' spectra_terms<D>',a)
        s=s[:a]+' v+=polar<D>(n,L,x,g1,r,full,p+42+5*int(p[41]));'+s[b:]
        j=s.index('template<int D> double correction')
        s=s[:j]+Path('lowq/polar.h').read_text()+s[j:]
        """+code[ix:]
    env=vars(guide).copy();exec(code,env);env['extended']()
def sample_guide(id,tag,seed,spec,mu=None,ratio=.2,label='pilot'):
    a=initcase(id);m=model(a);z=get(tag)
    q=np.array(z['params'])
    if mu is None:mu=z['stats']['T'][0]
    c=mu*ratio
    assert len(q)==m.base+106+5*int(q[m.base+105])
    lib=ct.CDLL('./lowq/guide'+m.key+'.so');lib.sample.argtypes=m.lib.sample.argtypes;lib.sample.restype=None;m.lib=lib
    m.activate=lambda p:np.ascontiguousarray(np.r_[p,c,mu],float)
    y=m.draw(q,seed,*spec);w=1/(c+y[:,:,3]);w/=w.mean()
    h=bank(tag);np.testing.assert_allclose(m.ev(q,h[0,:6,7:])[:,0],h[0,:6,0],atol=1.e-7,rtol=0)
    key=label+id
    np.save(cache/key,y)
    def jack(v):return err(leave(w*v)/leave(w))
    def diff(w,v):return (w*v).mean(1)/w.mean(1)
    e=y[:,:,5];x=diff(w,e)
    def zval(t):return t.mean()/t.std(ddof=1)*np.sqrt(len(t))
    k=e.shape[1]//2;v=diff(w[:,:k],e[:,:k])-diff(w[:,k:],e[:,k:])
    meta=dict(parent=tag,c=c,mu=mu,seed=seed,spec=spec,acceptance=y[:,-1,6].mean(),E=jack(e),balance=jack(y[:,:,2]-y[:,:,3]),T=jack(y[:,:,2]),
        ess=1/(w*w).mean(),groups=zval(x[::2]-x[1::2]),time=zval(v),peak=y[:,:,3].max(),count=(y[:,:,3]>4*mu).sum())
    print(key,meta,flush=True);write(key,meta)
if __name__=='__main__':
    build()
    sample_guide('B90','profileB90',181005400,[16,896,4300,7])
    sample_guide('S74','P30S74',181007400,[16,880,4000,6])
    sample_guide('B90','profileB90',182005400,[16,864,4600,7],446,90/446,'alt')
