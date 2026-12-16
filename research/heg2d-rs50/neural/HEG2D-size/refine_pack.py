# SPDX-License-Identifier: Apache-2.0
"""Small replay arrays. Restrict large matrices to the tested subspaces."""
from refine_holdout import *
def pack(name):
    cap=name in ('neural','second')
    if cap:
        t=rt.dev.load(name)
        V=np.stack(list(directions().values()))
    else:
        t=rt.cached(int(name))
        V=np.stack(list(models(int(name)).values()))
    q=np.eye(V.shape[1])[np.any(V!=0,axis=0)]
    np.testing.assert_allclose(V@q.T@q,V,atol=1e-10)
    z,a,l,h=t
    np.savez_compressed(root/('small_'+name+'.npz'),z=z,q=q,a=a@q.T,l=l@q.T,h=q@h@q.T)
def unpack(name):
    f=np.load(root/('small_'+name+'.npz'))
    q=f['q']
    return f['z'],f['a']@q,f['l']@q,q.T@f['h']@q
def development():
    t=[rt.dev.load(n) for n in ('train','repeat')]
    d,h=[np.mean(a,axis=0) for a in zip(*[response(*a) for a in t])]
    out={}
    for key,ix in dict(pair=slice(6),spin=slice(6,12),local=slice(12,24),charge=slice(24,None),pairs=slice(12),all=slice(None)).items():
        for reg in [.001,.1,1.]:
            b=step(d,h,ix,reg)
            out[key+str(reg)]=dict(b=b,estimate=-d@b-b@h@b,checks=[score(a,b) for a in t])
    return dict(d=d,h=h,labels=labels,scan=out)
if __name__=='__main__':
    for name in ('30','50','neural','second'):pack(name)
    save(root/'development.json',development())
