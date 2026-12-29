# SPDX-License-Identifier: Apache-2.0
"""Dilation forecasts from the measured 32 density component covariances."""
from math import sqrt,hypot,isclose
from ledger import D,read
import json
import argparse


def predict(row):
    (T,t),(V,v),(E,e)=map(row.get,['T','potential','E'])
    assert isclose(T+V,E,abs_tol=1.e-7)
    # T and V have the same denominator. E=T+V holds in each chain deletion.
    cov=.5*(e**2-t**2-v**2)
    assert abs(cov)<=t*v+1.e-8
    def combine(a,b):
        return [a*T+b*V,sqrt((a*t)**2+(b*v)**2+2*a*b*cov)]
    out={str(s):combine((32/s)**2,32/s) for s in [30,31,32,33]}
    r0=-32*T/V
    dx,dy=-32/V,32*T/V**2
    out.update(cov=cov,zero=[r0,combine(dx,dy)[1]])
    return out


def main():
    a=read(D/'verified.json')['data']
    b=read(D/'verifiedTarget.json')['data']
    answer={}
    for n in ('64','128'):
        answer[n]={}
        for sel,z in [('Short',a[n]['inner']),('Mixed',a[n]['mixed']),('Selected',b[n]['summary'])]:
            out={key:predict(z[key]) for key in ('G','C','gap')}
            for s in ('30','31','32','33'):
                x,y=out['G'][s],out['C'][s]
                assert isclose(x[0]-y[0],out['gap'][s][0],abs_tol=1.e-7)
                assert isclose(hypot(x[1],y[1]),out['gap'][s][1],abs_tol=1.e-7)
            answer[n][sel]=out
            print(n,sel,'zero',out['gap']['zero'],'33',out['gap']['33'])
    return answer


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--save',action='store_true')
    a=ap.parse_args()
    z=main()
    if a.save:
        with (D/'forecast.json').open('x') as f:
            json.dump(z,f,indent=1,allow_nan=False)
            f.write('\n')
    else:
        assert z==read(D/'forecast.json')
