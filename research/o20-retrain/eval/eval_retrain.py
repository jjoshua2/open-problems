# Evaluate the freshly retrained O-20 checkpoints on the archived (a,b: rs50) and new (c,d: rs42) bridge samples.
import sys
from pathlib import Path
sys.path.insert(0,'/workspace/o20_init_lock/src_c0732059/research/heg2d-rs50/neural/HEG2D-size')
import length_bridge as lb
lb.folder=Path('/workspace/o20_init_lock/eval')
lb.path.cache_clear()
import length_score as ls
ls.folder=lb.folder
from base import save
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='eval':
        for k in sys.argv[2:]:
            for i in (1,0): lb.evaluate(k,i)
    elif mode=='score':
        d={}
        for k in 'abcd':
            for i in (0,1):
                v=d[k+str(i)]=ls.window(k,i)
                save(lb.folder/f'{k}{i}.json',v)
                print(k,i,v['ok'],[n for n,s in v['gains'].items() if not s['admit']],flush=True)
        save(lb.folder/'summary.json',ls.summary(d))
