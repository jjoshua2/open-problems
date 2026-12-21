"""Checks requiring only NumPy and the archived results, no raw walker files."""
import json,numpy as np
from pathlib import Path
from moves import ResidualMoves
from evaluator import log_patch,make_square,_read
root=Path(__file__).resolve().parent/'data'
def verify():
    rng=np.random.default_rng(4664);errs=[]
    for d,n,tri in [(2,64,True),(2,74,False),(2,114,False),(3,54,False),(3,128,False)]:
        x=rng.normal(size=(n,d))*3
        p=rng.normal(size=31)*1.3
        m=ResidualMoves(x,p,tri)
        a=log_patch(np,x,p,tri);errs.append(abs(m.gate(m.raw)-a))
        for j in range(36):
            i=rng.integers(n);v=rng.normal(size=d)*2.8
            delta=m.move(i,v)
            x[i]=v;z=log_patch(np,x,p,tri)
            errs.append(abs(z-a-delta));a=z
            errs.append(abs(delta-m.move(i,v,True)))
            errs.append(abs(m.gate(m.raw)-a))
    print('180 proposals, maximum log or ratio discrepancy',max(errs))
    assert max(errs)<1e-9
    for key,w in _read()['square'].items():
        n=w['n'];f=make_square(key)
        x=rng.normal(size=(n,2))*120
        s,l=f(x);x[[1,2]]=x[[2,1]];x[2,1]+=30*np.sqrt(n*np.pi)
        t,v=f(x);assert t==-s and abs(l-v)<1e-7
    for file in root.glob('*.json'):
        z=json.loads(file.read_text(),parse_constant=lambda s:float(s))
        def finite(x):
            if isinstance(x,list):return all(map(finite,x))
            if isinstance(x,dict):return all(map(finite,x.values()))
            return not isinstance(x,float) or np.isfinite(x)
        assert finite(z),file.name
        if file.stem.startswith('paired'):
            a=lambda k:z[k][0]
            assert abs(a('total')-a('alternations')-a('quadBlock'))<1.e-7
            assert abs(a('alternations')-a('ampAtOld')-a('orbitalAfterAmp'))<1.e-7
            assert abs(a('alternations')-a('orbitalAtQ')-a('ampAfterOrbital'))<1.e-7
        if file.stem.startswith('force'):
            assert abs(sum(z[k][0] for k in ('potential','radial','triple','mixed','determinant'))-z['total'][0])<1.e-6
        if file.stem=='export':
            assert all(a['log']<1.e-7 and all(q[1]<0 for q in a['compression']) for a in z.values())
    print('Checked',len(list(root.glob('*.json'))),'archived records.')
if __name__=='__main__':verify()
