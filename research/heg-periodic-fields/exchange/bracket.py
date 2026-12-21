"""Test a local linear interpolation of the matched trial gaps on new crystal chains."""
from interpolate import *
def bracket(r):
    s,p=model(r,True)
    seed=87000000+r*1000
    y=s.draw(p,seed,24,3200,1024,6)
    z=dict(stats=desc(y),peaks=s.peaks(y),seed=seed,params=p.tolist(),projection=proj(s,p,y,seed+50))
    v=read('focusfluid64_'+str(r))['stats']['E']
    en=z['projection']['energy']
    z['gap']=[en[0]-v[0],np.hypot(en[1],v[1])]
    print(r,z['gap'],z['stats'],flush=True)
    dump('bracket'+str(r),z)
if __name__=='__main__':
    for r in (31,33):bracket(r)
