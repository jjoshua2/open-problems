"""Offline checks with NumPy, without generating Monte Carlo trajectories."""
from pathlib import Path
import json
import numpy as np
from patch import frozen,log_patch,make_square,_read
from increment import FrozenMoves
root=Path(__file__).resolve().parent/'data'
def invalid(x):raise ValueError(x)
data={p.stem:json.loads(p.read_text(),parse_constant=invalid) for p in root.glob('*.json')}
assert max(x['log'] for x in data['parity'].values())<1e-8
assert max(x['explicit'] for x in data['verify'].values())<1e-9
for k,z in data.items():
    if 'verify' in z and 'energy' in z['verify']:
        v=z['verify']
        assert max(v['grad'],v['log'])<1e-7 and v['energy']<.003,k
    if k.startswith('frozen'):
        name=z['tag'];d=3 if name.startswith('follow') else 2
        n=54 if d==3 else (64 if name.startswith('bf') else int(name.split('_')[0][4:]))
        r=int(name[6:] if d==3 else name.split('_')[1])
        np.testing.assert_allclose(frozen(d,n,r),z['patch'],rtol=1e-12,atol=1e-12)
def compare(x,y):np.testing.assert_allclose(x,y,rtol=1e-10,atol=1e-9)
s=data['summary']
for v in s['phase'].values():
    a,b=v['projected'],v['fluid']
    compare(v['gap'],[a[0]-b[0],np.hypot(a[1],b[1])])
for k in s['square114']['keys']:compare(data[k]['patch'],data['softbare114_30']['patch'])
q=np.array([data[k]['stats']['E'] for k in s['square114']['keys']])
compare(s['square114']['energy'],[q[:,0].mean(),np.linalg.norm(q[:,1])/len(q)])
rng=np.random.default_rng(712849)
for key,z in _read()['square'].items():
    n=z['n'];r=z['rs'];f=make_square(key)
    compare(z['patch'],data[key]['patch'])
    L=r*np.sqrt(np.pi*n)
    x=rng.random((n,2))*L
    a,b=f(x);assert abs(a)==1
    x[[0,1]]=x[[1,0]];x[0,0]+=L
    compare(f(x),[-a,b])
    assert all(v[1]<0 for v in data['parity'][key]['compression'].values())
errors=[]
for d,n,tri,r in [(2,64,True,34),(2,74,False,30),(2,114,False,34),(3,54,False,90),(3,128,False,100)]:
    x=rng.normal(size=(n,d))*4
    p=frozen(d,n,r)
    m=FrozenMoves(x,r,tri)
    def full():return log_patch(np,x,p,tri)
    last=full();compare(last,m.log())
    for j in range(40):
        i=rng.integers(n);v=rng.normal(size=d)*5
        delta=m.move(i,v);before=m.log()
        x[i]=v;new=full()
        errors.append(abs(delta+last-new))
        compare(last,before);compare(delta,new-last)
        compare(m.move(i,v,True),delta);compare(m.log(),new)
        last=new
print('Checked',len(data),'JSON records,',len(_read()['square']),'states,',len(errors),'moves. Max log-ratio error',max(errors))
