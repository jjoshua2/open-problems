"""Prospective model-family test of the spin angular response. No energy comparisons."""
import sample,spin,law
from base import *
import inspect
def changes():
    src=inspect.getsource(sample.sample)
    src=src.replace('    env=dict',"""    src=src.replace('co[[39,72]]*=120/64','co[1:19]*=np.sqrt(r/32);co[19:40]*=np.sqrt(r/32);co[42:73]*=np.sqrt(r/32);co[[39,72]]*=120/64')
    env=dict""")
    z=dict(vars(sample));exec(src,z);return z['sample']
if __name__=='__main__':
    fnc=changes()
    for r in (10,20):
        seed=157000000+10000*r
        for j,t in enumerate([[1,0],[1,1]]):
            key='sp'+str(r)+str(t[0])+str(t[1])+'_'+str(seed+j*1000)
            fnc(t,seed+1000*j,r,(12,432,1900,5));spin.run(key)
        law.evaluate(r,seed,nt=2)
