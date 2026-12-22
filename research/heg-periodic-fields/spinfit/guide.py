"""Sample psi^2 + (K/c)|grad psi|^2 for a finite-variance kinetic check. Square kernel."""
from run import *
def compile_guide():
    env={};exec(Path('spinfit/build.py').read_text().rsplit('exec(code,d)',1)[0],env)
    code=env['code'].replace('spinfit/{name}.so','spinfit/guide{name}.so')
    code=code.replace("make('cube',square(d['s'],69))",'')
    code=code.replace('    cmd=',"""    s=modify(s)
    cmd=""")
    def modify(s):
        before='double v=eval(z,q),ratio=2*(v-l);'
        assert before in s
        s=s.replace('double l=eval(x,g);','''double l=eval(x,g);
 auto T=[&](double* v){double gg=0;for(int j=0;j<h;j++)gg+=sq(v[j]);return (5e5/n/r/r)*gg;};
 auto driftfac=[&](double t){return min(1.,2850./(500.+t));};
 ''')
        s=s.replace('dx[j]=s*(noise(rng)+drift*','dx[j]=s*(noise(rng)+drift*driftfac(Tg)*')
        s=s.replace('double drift=rw?0:s;', 'double drift=rw?0:s;double Tg=T(g);')
        s=s.replace(before,'double v=eval(z,q),Tq=T(q),ratio=2*(v-l)+log((500+Tq)/(500+Tg));')
        s=s.replace('/s-drift*clamp(g','/s-drift*driftfac(Tg)*clamp(g').replace('/s+drift*clamp(q','/s+drift*driftfac(Tq)*clamp(q')
        assert s.count('driftfac(')==3
        return s
    env['d']['modify']=modify;exec(code,env['d'])
def guide(id,seed,spec,prefix='guide'):
    a=initcase(id);m=model(a);tag='P30'+id;q=np.array(get(tag)['params'])
    lib=ct.CDLL('./spinfit/guidesquare.so');lib.sample.argtypes=m.lib.sample.argtypes;lib.sample.restype=None;m.lib=lib
    y=m.draw(q,seed,*spec);w=1/(500+y[:,:,3]);w/=w.mean()
    def jack(v):return leave(w*v)/leave(w)
    def diff(w,v):
        x=(w*v).mean(1)/w.mean(1);return x
    e=y[:,:,5];x=diff(w,e)
    def z(t):return t.mean()/t.std(ddof=1)*np.sqrt(len(t))
    v=diff(w[:,:len(w[0])//2],e[:,:len(w[0])//2])-diff(w[:,len(w[0])//2:],e[:,len(w[0])//2:])
    meta=dict(seed=seed,spec=spec,acceptance=y[:,-1,6].mean(),E=err(jack(e)),balance=err(jack(y[:,:,2]-y[:,:,3])),
        ess=1/(w*w).mean(),groups=z(x[::2]-x[1::2]),time=z(v),peak=y[:,:,3].max(),countOver10000=(y[:,:,3]>1e4).sum())
    print(tag,meta,flush=True)
    put(prefix+id,meta);np.save(cache/(prefix+id),y)
if __name__=='__main__':
    compile_guide()
    guide('S114',163011400,[24,1120,4200,6])
    guide('S114',165011400,[16,896,4600,7],'guide2')
