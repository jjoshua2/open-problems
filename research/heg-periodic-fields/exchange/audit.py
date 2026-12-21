"""Repeat the fluid measurements at both flagged bracket points and the 34 reversal."""
from interpolate import *
from texturetest import check
def audit(r):
    s,p=model(r,False);seed=88000000+r*1000
    key='audit'+s.tag
    y=s.draw(p,seed,24,4800,1152,7)
    z=dict(stats=desc(y),peaks=s.peaks(y),seed=seed,params=p.tolist())
    np.save(cache/key,y);dump(key,z)
    print(key,z['stats'],flush=True)
    check(key)
if __name__=='__main__':
    for r in (31,33,34):audit(r)
