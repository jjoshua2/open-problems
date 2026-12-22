"""Independent seeds. The primary contrasts are Im(11-10), Im(01-10) above k=3."""
import sample,spin
from base import *
def extension():
    keys=[]
    for j,t in enumerate([[1,0],[1,1],[0,1]]):
        seed=146100000+j*1000
        key='sp32'+str(t[0])+str(t[1])+'_'+str(seed)
        if not (cache/(key+'.npy')).exists():sample.sample(t,seed)
        spin.run(key);keys.append(key)
    spin.analyze(keys,'contrast2')
if __name__=='__main__':extension()
