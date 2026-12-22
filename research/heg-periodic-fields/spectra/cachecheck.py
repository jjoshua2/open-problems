"""Exact O(N) incremental change of the added factor. PYTHONPATH=spectra:joint:response:exchange."""
from moves import ResidualMoves
from pade import fields,make_square,log_pade,weights
from validate import prepare,bank,np,save,Path,json
class PadeCache(ResidualMoves):
    def __init__(self,x,rec):
        self.shape=rec['shape'];n,d=x.shape;c=rec['coeff'];self.co=np.array(c[30:])
        super().__init__(x,c[:30]+[n*rec['offsetPerParticle']])
        self.k=2*np.pi/self.H[0,0]
        self.G=np.empty((2,n,d))
        for i in range(n):
            h=self.h(i,x[i]);self.G[:,i]=h.sum(1)
            self.raw+=self.co@((self.G[:,i]**2).sum(1)-(h*h).sum((1,2)))
    def h(self,i,x):
        h=fields(np,x-self.x,self.k,*self.shape)
        h[:,i]=0.
        return h
    def gate(self,v):return v
    def move(self,i,x,accept=False):
        old=self.raw;v=self.h(i,self.x[i]);w=self.h(i,x)
        ds=v-w;ds[:,i]=-ds.sum(1)
        t=self.co@((ds*(2*self.G+ds)).sum((1,2))-2*((w*w).sum((1,2))-(v*v).sum((1,2))))
        z=super().move(i,x,accept)
        if accept:self.raw+=t;self.G+=ds
        return np.arcsinh(old+z+t)-np.arcsinh(old)
def record(id,name):
    m,p,q=prepare(id,name);c=q[-36:]
    return dict(coeff=np.r_[c[:30],c[31:33]].tolist(),offsetPerParticle=c[30]/m.n,shape=c[-3:].tolist(),dimension=m.d)
def test(id):
    name='P25' if id.startswith('S') else 'Dsoft';m,p,q=prepare(id,name);rec=weights(name)
    y=bank('direct'+id)[0,:10];x=y[:,7:].reshape(-1,m.n,m.d)
    a=m.ev(q,x);b=m.ev(p,x)
    out=dict(patch=max(abs(a[:,0]-b[:,0]-np.array([log_pade(np,u,rec) for u in x]))))
    if m.d==2:
        f=make_square(m.n);s,l=np.array([f(30*u) for u in x]).T
        assert np.all(s==a[:,2])
        out['fullLog']=max(abs(l-a[:,0]))
        u=x[0].copy();u[[2,3]]=u[[3,2]];u[7,0]+=np.sqrt(m.n*np.pi)
        t,v=f(30*u);assert t==-s[0];out['exchangeAndPeriod']=abs(v-l[0])
    rng=np.random.default_rng(156000000+m.n);u=x[0].copy();h=PadeCache(u,rec);e=0.
    for j in range(120):
        i=rng.integers(m.n);pos=u[i]+rng.normal(size=m.d)*(.4 if j%6 else 7.)
        v=log_pade(np,u,rec);z=u.copy();z[i]=pos;w=log_pade(np,z,rec);go=j%4!=2
        e=max(e,abs(h.move(i,pos,go)-(w-v)),abs(np.arcsinh(h.raw)-(w if go else v)))
        if go:u=z
    out['increment']=e;assert max(out.values())<1.e-8
    return out
if __name__=='__main__':
    records={name:record(id,name) for name,id in [('P25','S74'),('Dsoft','B90')]}
    Path('spectra/weights.json').write_text(json.dumps(records,indent=1)+'\n')
    out={id:test(id) for id in ('S74','S114','B90')}
    print(out);save('portable',out)
