# SPDX-License-Identifier: Apache-2.0
"""Analytic log-time derivatives from the saved profiles. No fitting to repeat energies."""
from profile_time import evaluate,measure,compare
from pathlib import Path
import json,sys
import numpy as np

def derivatives(z):
    _,_,p,q,m,n,u,v,w=z.transpose(2,0,1)
    def energy(h):
        x=evaluate(z,np.exp(h),np.exp(-h))
        return measure(x[:,:,0],x[:,:,1])[0]
    val=evaluate(z,1.,1.)
    e=val[:,:,1]
    a=np.exp(val[:,:,0]-val[:,:,0].max())
    a/=a.sum()
    avg=lambda x:np.sum(a*x)
    de=m-n+2*(u-w)
    dde=m+n+4*(u+w)
    dl=2*(p-q)
    dl-=avg(dl)
    ddl=2*(p+q)
    g=avg(de)+avg((e-avg(e))*dl)
    H=avg(dde)+2*avg(de*dl)+avg((e-avg(e))*(ddl+dl*dl))
    h=5.e-4
    x,y=energy(h),energy(-h)
    np.testing.assert_allclose(g,(x-y)/(2*h),atol=5.e-5,rtol=0)
    np.testing.assert_allclose(H,(x+y-2*energy(0))/h**2,atol=5.e-4,rtol=0)
    return np.array([g,H])
def run():
    data={p.stem:np.load(p)['poly'] for p in sorted(Path('profile').glob('*.npz'))}
    train=['21_P_21_0_75','37_P_37_0_40']
    g,H=np.mean([derivatives(data[s]) for s in train],axis=0)
    assert H>0
    factor=np.exp(-g/H)
    out=dict(factor=float(factor),training=train)
    for s,z in data.items():
        def get(a,b):
            y=evaluate(z,a,b)
            return measure(y[:,:,0],y[:,:,1])
        ref=get(1.,1.)
        out[s]=dict(slope_curvature=derivatives(z).tolist(),
                    newton=compare(get(factor,1/factor),ref),
                    scan={str(a):compare(get(a,1/a),ref) for a in (1.05,1.1,1.15,1.2)})
    return out
if __name__=='__main__':
    d=run()
    print('factor',d['factor'])
    for s,r in list(d.items())[2:]:
        print(s,np.round(r['slope_curvature']+r['newton'],4))
    p=Path('response.json')
    if '--write' in sys.argv:p.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')
    else:
        def check(a,b):
            if isinstance(a,dict):
                assert a.keys()==b.keys()
                for k in a:check(a[k],b[k])
            elif isinstance(a,list) and isinstance(a[0],str):assert a==b
            else:np.testing.assert_allclose(a,b,rtol=0,atol=1.e-8)
        check(d,json.loads(p.read_text()))
