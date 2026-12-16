# SPDX-License-Identifier: Apache-2.0
"""Post hoc paired decomposition. Average marginal savings over both switch orders."""
from results import *
def decompose(label):
    from scipy.optimize import minimize_scalar
    row=load(label)[1][1]
    def measure(a):return stats(evaluate(row,a))
    r,p,m,b=[measure(a) for a in [reference,reference+(2/3)*P,simple-(2/3)*P,simple]]
    def mean(u,v):return [(x+y)/2 for x,y in zip(u[:3],v[:3])]
    pair=contrast(mean(p,b),mean(r,m))
    motion=contrast(mean(m,b),mean(r,p))
    np.testing.assert_allclose(pair[0]+motion[0],contrast(b,r)[0])
    result=minimize_scalar(lambda z:measure(reference+z*(simple-reference))[0],bounds=(0,1),method='bounded')
    return dict(pair=pair,motion=motion,pair_only=contrast(p,r),motion_only=contrast(m,r),
                combined=contrast(b,r),best_on_same_data=result.x)
if __name__=='__main__':
    out={s:decompose(s) for s in test+replicas}
    save('effects.json',out)
    for k,r in out.items():
        print(k,'pair %+.2f±%.2f motion %+.2f±%.2f pair only %+.2f±%.2f motion only %+.2f±%.2f fit %.3f'%(*r['pair'],*r['motion'],*r['pair_only'],*r['motion_only'],r['best_on_same_data']))
