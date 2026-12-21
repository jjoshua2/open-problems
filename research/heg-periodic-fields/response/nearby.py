"""Freeze the trained changes at 32 and interpolate the underlying model as before."""
from engine import *
def run(r,c,seed):
    tag='interp'+('crystal' if c else 'fluid')+'64_32'
    m=Trial(tag,32)
    p=np.array(result('alt'+tag)[-1]['params'])
    # Substitute original uncorrected interpolation, preserve new orbitals and residual coefficients.
    _,u=original(r,c);p[:m.base]+=u-m.parent[:m.base]
    m.r=r;m.s.r=r;m.K=5.e5/64/r**2
    key=('localC' if c else 'localF')+str(r)
    y=m.draw(p,seed,20,896,3400,6)
    a=m.details(p,y,seed);dump(key,a);np.save(cache/key,y)
    print(key,a['projection']['energy'] if c else a['stats']['E'],a['stats']['groups'],a['stats']['time'],flush=True)
if __name__=='__main__':
    for r in [31,34,33]:
        for c in [False,True]:
            run(r,c,95200000+r*1000+100*int(c))
