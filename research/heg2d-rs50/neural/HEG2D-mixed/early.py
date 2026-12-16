# SPDX-License-Identifier: Apache-2.0
"""Predict the four late corners from the starting state and two early map steps."""
from data import *


def extrapolate(base,r1,r2,d):
    # Interpolate e,l,m through 0,h,2h. K needs an intercept, use linear secant instead.
    h=8*d
    def quad(u,v):
        return h*u+h*(h-1)/2*(v-2*u)
    e=base[:,:,1]
    return (quad(r1[0],r2[0]),e+quad(r1[1]-e,r2[1]-e),r1[2],quad(r1[3],r2[3]),
            r1[4]+(h-1)*(r2[4]-r1[4]))


def test(k,folder='draws'):
    base,rs,_=fresh(k,folder)
    rows=[extrapolate(base,*rs[:2],d) for d in [.5,1.]]
    out={}
    for label,sl in [('all',slice(None)),('pilot',slice(12)),('validation',slice(12,None))]:
        pred=corners(rows,sl)
        actual=corners(rs[2:],sl)
        out[label]={'pred':details(pred),'actual':details(actual)}
        out[label]['residual']=contrasts([tuple(u-v for u,v in zip(stats(a),stats(b)))
                                            for a,b in zip(pred,actual)])
        for name in ['ess','peak_chain']:del out[label]['residual'][name]
    return out


if __name__=='__main__':
    out={k:test(k) for k in targets}
    for k,d in out.items():
        print(k)
        for s,j in [('all','pred'),('all','residual'),('pilot','pred'),('validation','actual')]:
            print(s,j,np.round([d[s][j][i] for i in keys],2).tolist())
    save('early.json',out)
