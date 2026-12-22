"""Recheck 32 on longer independent streams and transport the same analytic family across density."""
import prospect,inspect
from forecast128 import *
def density(r):
    source=inspect.getsource(prospect.sample)
    source=source.replace('ch,m,burn,thin=cfg[\'spec\'];r=32;n=N',f'ch,m,burn,thin=[16,640,5500,6];r={r};n=N;seed={185000000+r*10000}+1000*j')
    source=source.replace('co[[39,72]]*=n/64','co[1:40]*=np.sqrt(r/32);co[42:73]*=np.sqrt(r/32);co[[39,72]]*=n/64')
    source=source.replace('tri128_',f'dens128_{r}_').replace('run128_',f'dens128_{r}_')
    env=dict(vars(prospect));exec(source,env)
    for j in [0,1]:env['sample'](j)
if __name__=='__main__':
    for r in [32,30,33,31]:density(r)
