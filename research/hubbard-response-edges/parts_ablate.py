"""Post-hoc ablation on the same samples. No extra fit, no promotion test."""
import json
from pathlib import Path
import numpy as np
from parts_fit import load
from joint import cost,contrast
from analyze import save

def run(n,tag):
    lock=json.loads(Path('parts_coeff.json').read_text())
    (K,R,b,y),_=load(n,tag,lock['spec'][str(n)])
    c=np.array(lock['coefs']['product'])
    old=np.zeros_like(c);old[:2]=lock['coefs']['pooled']
    def apply(a):
        assert abs(a).sum()<.14
        return cost(K,1+b@a,1+y@a)*R
    z=apply(old)
    for name,start,end in [('pooled_change',0,2),('linear',2,15),('odd_cross',15,28),
                           ('even_cross',28,41),('products',15,41),('channels',2,41),('full',0,41)]:
        a=old.copy();a[start:end]=c[start:end]
        t=apply(a)
        d,se,worst=contrast((1,t),(-1,z))
        print(n,tag,name,np.round(1.e6*np.array([-d,se]),3))
        yield dict(ly=n,group=tag,block=name,gain=-d,se=se,least=-worst)
if __name__=='__main__':
    groups=[(16,'bridge'),(32,'bridge'),(16,'rep'),(16,'newenv'),(32,'newenv')]
    save('parts_ablate.csv',[r for z in groups for r in run(*z)])
