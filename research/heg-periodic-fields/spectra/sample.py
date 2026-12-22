"""Replay the published 120-electron twists, retaining the coordinates for spectral analysis."""
import inspect
from base import *
from twists import *
import twists
def sample(t,seed,r=32,settings=(16,512,2400,5)):
    key='sp'+str(r)+str(t[0])+str(t[1])+'_'+str(seed)
    src=inspect.getsource(twists.run).replace('r=32;',f'r={r};').replace('Y=runlib(x,seed)','Y=runlib(x,seed);np.save(cache/key,Y)')
    env=dict(vars(twists),key=key,store=lambda k,a:save(key,a))
    exec(src,env)
    env['run'](t,seed,settings)
if __name__=='__main__':
    for j,t in enumerate([[1,0],[1,1],[0,1]]):sample(t,145100000+j*1000)
