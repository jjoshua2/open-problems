# SPDX-License-Identifier: Apache-2.0
"""One scalar Newton step in the direction from P+Q to 2P+6C."""
from fit_terms import *
direction=P-Q+6*C
def response(row):
    y=evaluate(row,ref)
    w=weigh(y[:,:,0])
    e=y[:,:,1]
    avg=lambda a:(a*w).sum()
    _,_,F,M,K=row
    l=2*F@direction
    l-=avg(l)
    de=(M+2*K@ref)@direction
    d2e=2*(K@direction)@direction
    g=avg(de)+avg((e-avg(e))*l)
    h=avg(d2e)+2*avg(l*de)+avg((e-avg(e))*l*l)
    def value(z):return stats(row,ref+z*direction)[0]
    d=.001
    a,b=value(d),value(-d)
    np.testing.assert_allclose((a-b)/(2*d),g,rtol=0,atol=1e-4)
    np.testing.assert_allclose((a+b-2*value(0))/d**2,h,rtol=0,atol=5e-4)
    return g,h
def step(rows):
    g,h=np.mean([response(r) for r in rows],axis=0)
    assert h>0
    return float(np.clip(-g/h,0.,1.))
if __name__=='__main__':
    data=load()
    for keys,tests,_ in folds:
        h=step([data[k] for k in keys])
        print(keys,h)
        for k in tests:
            for d in [data[k],unpack(np.load('detail/'+k+'.npz')['z'])]:
                print(k,np.round(contrast(stats(d,ref+h*direction),stats(d,ref)),3))
