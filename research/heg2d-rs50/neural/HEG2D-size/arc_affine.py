# SPDX-License-Identifier: Apache-2.0
"""Duration transfer inside the positive spectral family."""
from arc_lock import *
def extrapolate(j,start=16,end=20,mode='affine'):
    x,y=[model(a,'fit') for a in (start,end)]
    d=(j-start)/(end-start)
    b=x+d*(y-x)
    if mode=='power':b=j/end*y
    # Interpolate the numerator factors in the spectral square itself, not its coefficients.
    def linear(v):return [v[0],np.sqrt(max(0,v[1]+v[2])),np.sqrt(v[1]*16)]
    if mode in ('affine','reduced','slope'):
        g,h=map(lambda z:np.array(linear(z)),(x,y))
        b[:4]=square(*(g+d*(h-g)))
    if mode=='slope':b[:4]=y[:4]*j/end
    return b
def extended():
    result={}
    for j in [16,20,24,28,32,36,40]:
        b=extrapolate(j)
        old=vec(j)
        mix=old.copy()
        mix[:4]=b[:4]
        pair=old.copy()
        pair[4:]=b[4:]
        d=dict(old=old,fit=b,pair=pair,spectral=mix,line=model(20,'fit')*j/20,
               chord=extrapolate(j,mode='raw'),slope=extrapolate(j,mode='slope'))
        if j<=28:d['previous']=model(j,'fit')
        result[str(j)]={key:dict(b=v) for key,v in d.items()}
    return dict(proposal=versions(26,50,long)['center']*3.5,pred=result)
if __name__=='__main__':save(root/'far_lock.json',extended())
