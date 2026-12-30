# ablate.py SRC.npz OUT.npz none|motion|full : the averaged state of a training file, with the named pair terms kept and the others taken out
import sys,json; sys.path[:0]=['/home/user/pmrun2/train','/home/user/pmrun2']
from vmc import *
s=dict(np.load(sys.argv[1],allow_pickle=True)); p={k[2:]:np.asarray(v) for k,v in s.items() if k.startswith('p_')}; p=unflat(s['avg'],p,[str(k) for k in s['keys']]); M=('f0','f2','e0','e2')
drop={'none':M+('cl',),'motion':('cl',),'full':()}[sys.argv[3]]
np.savez(sys.argv[2],cfg=s['cfg'],x=s['x'],**{'p_'+k:np.asarray(v) for k,v in p.items() if k not in drop}); print(sorted(p),'dropped',drop)
