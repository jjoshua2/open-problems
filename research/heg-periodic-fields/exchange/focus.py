"""Independent local texture runs around the 32 signal, same nodal and radial interpolation."""
from interpolate import *
from texturetest import check
def draw_point(r):
    s,p=model(r,False);seed=85000000+r*1000
    tag='focus'+s.tag
    y=s.draw(p,seed,28,3200,1216,6);v=dict(stats=desc(y),peaks=s.peaks(y),seed=seed,params=p.tolist())
    np.save(cache/tag,y);dump(tag,v)
    print(tag,v['stats']['E'],v['stats']['groups'],v['stats']['time'],flush=True)
    check(tag)
if __name__=='__main__':
    for r in (32,31,33):draw_point(r)
