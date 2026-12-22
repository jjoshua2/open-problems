"""Reference logs, periodicity, permutation and sequential moves."""
from start import *
from increment import ResidualCache
import evaluator as ev
def trial(id):
    n=int(id[1:]) if id[0]=='S' else 54;d=2 if id[0]=='S' else 3
    x=bank('f'+id)[0,:6];p=ev._read()['residuals']['S74' if d==2 else 'B90']
    L=(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
    pos=x[0,7:].reshape(n,d).copy()
    h=ResidualCache(pos,p);rng=np.random.default_rng(447710+n)
    def value(t):return ev.log_residual(np,t,p)
    e=0.
    for j in range(60):
        i=rng.integers(n);r=pos[i]+.35*rng.normal(size=d);go=j%4!=1
        v=value(pos);u=pos.copy();u[i]=r;z=value(u)
        e=max(e,abs(h.move(i,r,go)-(z-v)),abs(np.arcsinh(h.raw)-(z if go else v)))
        if go:pos=u
    a=dict(move=e);assert e<1.e-10
    if d==2:
        f=ev.make_square('g'+str(n)+'_30')
        def check(row,direct):
            x=row[7:].reshape(n,d)
            s,l=f(x*30);assert s==row[1]
            return abs(l-row[0]-(0 if direct else value(x)))
        a['logs']=max(check(y,False) for y in x)
        if (cache/('direct'+id+'.npy')).exists():a['direct']=max(check(y,True) for y in bank('direct'+id)[1,:6])
        u=x[0,7:].reshape(n,d).copy()
        s,l=f(u*30);u[[1,2]]=u[[2,1]];u[5,0]+=L
        t,y=f(u*30);assert s==-t
        a['periodAndExchange']=abs(l-y)
        assert max(a.values())<2.e-8
    return a
if __name__=='__main__':
    rec={id:trial(id) for id in ['S74','S114','B90']}
    print(rec);store('reference',rec)
