"""Check packaged weights without training banks or regeneration."""
from package import *
from shells import features2
for item,p in json.load(open(root/'weights.json')).items():
    n,r=map(int,item.split('_'))
    g=(Large if (n,r) in paths else Gas)(n,r)
    x=g.draw(seed=511000,chains=2,count=1,burn=48)[:,0,7:].copy()
    fn=make(n,r)
    for key in p['variants']:
        params=params_for(n,r,key)
        b=draw(g,params['coeff'],2,x=x)
        np.testing.assert_allclose([fn(params,r*v) for v in x],b[:,[1,0]],atol=2e-8,rtol=1e-10)
    if isinstance(g,Large):
        base=g.draw(x=x)
        p=g.p[32:40].copy()
        g.p[32:40]=0.
        bare=g.draw(x=x)
        f=features2(g,x)[:,32:].transpose(0,2,1)@p
        np.testing.assert_allclose(f[:,0],base[:,0]-bare[:,0],atol=1.e-9)
        np.testing.assert_allclose(f[:,1:],base[:,6:]-bare[:,6:],atol=1.e-9)
    print(item,'OK',flush=True)

import evaluator3
from direct3 import donor3,coeff
for r in (30,40,60,70,80,90):
    instance=dict(model='HEG3D',lattice='sc',params=dict(rs=r,N_up=7,N_dn=7))
    params=evaluator3.params_for(instance)
    fn=evaluator3.make(instance)
    g=Gas(14,r)
    x=g.draw(seed=511000,chains=4,count=1,burn=64)[:,0,7:].copy()
    y=draw(g,donor3(r,6),6,x=x,spec=coeff(g))
    np.testing.assert_allclose([fn(params,r*v) for v in x],y[:,[1,0]],atol=2e-8,rtol=1e-10)
    print('14',r,'OK',flush=True)
