"""Archive consistency, exhaustive row-spin identity and portable-state smoke tests. NumPy only."""
import numpy as np
from state import data,lattice,weights,make,product,json
def finite(v):
    if isinstance(v,(list,dict)):
        for a in v.values() if isinstance(v,dict) else v:finite(a)
    elif isinstance(v,(int,float)):assert np.isfinite(v)
def read(tag):return json.loads((data/(tag+'.json')).read_text())
def check():
    for f in data.glob('*.json'):finite(json.loads(f.read_text()))
    summary=read('summary')
    for key,d in [('bcc',3),('tri',2)]:
        for r,s in summary[key].items():
            a,b=s['crystal'],s['fluid']
            np.testing.assert_allclose(s['gap'],[a[0]-b[0],np.hypot(a[1],b[1])])
            p=weights(d,float(r))
            assert len(p)==(13 if d==3 else 19) and p[0]>0
    for tag in ('crystal','zigzag','half','block'):
        for r in (30,37):
            x,L,_=lattice(2,tag);f=make(2,r,tag);q,e=f(x)
            assert q!=0 and np.isfinite(e)
            x[[2,5]]=x[[5,2]];assert f(x)[0]==-q
            x[0]+=L[0];assert f(x)[0]==q
    for f in data.glob('translate*.json'):
        row=json.loads(f.read_text());q=row['projection']
        assert .85<q['ess']<=1 and q['energy'][1]>0
        np.testing.assert_allclose(row['draw']['E'][0]-q['energy'][0],q['gain'][0],atol=1e-7)
    assert max(v['log'] for v in read('portable').values())<1e-7
    assert max(v['energy'] for v in read('verify').values())<.001
    for r in (30,34,37,40):assert read('bf64_'+str(r))['energy']<.05
    assert read('fixed64_40')['seed']!=read('freshfixed64_40')['seed']
    for d in read('filters'):
        scores=d['filters']
        assert 0<=scores['opt2']['loss']<scores['gem']['loss']<scores['one']['loss']
    for name,v in read('connected').items():
        np.testing.assert_allclose(v['connectedAdjusted'][0],v['adjusted'][0]-v['adjustedProduct'][0])
    # Reflection a -> -a-b cancels odd row differences, separately in each radial shell.
    x,y=np.indices((8,8))
    metric=np.minimum.reduce([(x+i)**2+(x+i)*(y+j)+(y+j)**2 for i,j in product((-8,0,8),repeat=2)])
    shells=np.unique(metric)[1:]
    def coeff(k):
        return np.array([(((-1.)**x)*((metric==m)&(np.minimum(y,8-y)==k))).sum()/2 for m in shells])
    c0,c1,c2,c3,c4=map(coeff,range(5))
    assert not (np.any(c1) or np.any(c3))
    for signs in product([-1,1],repeat=8):
        t=np.array(signs);s=(-1)**np.arange(8)[:,None]*t[None,:]
        C=(t*np.roll(t,2)).mean()
        D=(t*np.roll(t,4)).mean()
        corr=np.array([(t*np.roll(t,b)).mean() for b in range(8)])
        v=((-1.)**x)*corr[y]
        pair=np.array([v[metric==m].sum()/2 for m in shells])
        np.testing.assert_allclose(pair,c0+c2*C+c4*D)
        def shifted(a,b):return np.roll(s,(a,b),(0,1))
        def shell(v):return sum((s*shifted(*p)).mean() for p in v)
        v=[(1,0),(0,1),(1,-1)]
        assert np.all(sum(s==shifted(a*h,b*h) for a,b in v for h in [-1,1])==2)
        straight=sum((s==shifted(a,b))&(s==shifted(-a,-b)) for a,b in v)
        assert straight.mean()==(1+C)/2
        assert shell(v)==-1 and shell([(1,1),(2,-1),(-1,2)])==-C
        assert shell([(2,0),(0,2),(2,-2)])==1+2*C
    print('Passed finite-data, energy, evaluator and all 256 spin-row tests.')
if __name__=='__main__':check()
