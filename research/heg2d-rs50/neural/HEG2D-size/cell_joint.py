# SPDX-License-Identifier: Apache-2.0
"""Paired geometry minimax. Maximize worst predicted savings over two input metrics."""
from cell_learn import *
from scipy.optimize import minimize_scalar

def joint(a,b,idx,reg=.1):
    I=np.array(idx)
    def restrict(t):
        d,h=response(*t)
        H=h[np.ix_(I,I)]
        return d[I],H+reg*np.diag(H.diagonal())
    d,H=restrict(a)
    e,K=restrict(b)
    def mix(t):
        f=t*d+(1-t)*e
        G=t*H+(1-t)*K
        v=-.5*np.linalg.solve(G,f)
        return -.5*f@v,v
    best=minimize_scalar(lambda p:mix(p)[0],bounds=(0.,1.),method='bounded',options=dict(xatol=1e-12))
    p=min([0.,best.x,1.],key=lambda x:mix(x)[0])
    val,w=mix(p)
    v=np.zeros(40)
    v[I]=w
    assert min(-d@w-w@H@w,-e@w-w@K@w)>=val-1.e-6
    return dict(weight=p,v=v,gain=val)
joint_sets={'radial':range(4,10),'low':range(28,34),'four':range(34,37),'six':range(37,40),
            'angular':range(28,40),'all':[*range(4,10),*range(28,40)],
            'shape':[*range(4,22),*range(28,40)]}
def build():
    out={}
    for m,key in [(16,'old'),(16,'fit'),(24,'fit'),(32,'fit')]:
        a=get('tri42',m,key)
        b=get('metric',m,key)
        results={}
        print(m,key)
        for tag,ix in joint_sets.items():
            d=joint(a,b,ix)
            v=d['v']
            x,y=saving(a,v),saving(b,v)
            print(tag,np.round([d['weight'],d['gain'],*x['value'],*y['value']],4),x['admit'],y['admit'])
            results[tag]=dict(**d,tri=x,square=y)
        out[str(m)+key]=results
    return out
if __name__=='__main__':save(root/'joint.json',build())
