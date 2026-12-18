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
