"""One fixed replication of the positive sixfold signal, reported separately."""
from interpolate import *
from texturetest import check
if __name__=='__main__':
    s,p=model(34,False);seed=89034000
    key='holdfluid64_34'
    y=s.draw(p,seed,48,4800,1536,7)
    z=dict(stats=desc(y),peaks=s.peaks(y),seed=seed,params=p.tolist(),shape=list(y.shape[:2]),burn=4800,thin=7)
    np.save(cache/key,y);dump(key,z)
    print(key,z['stats'],flush=True)
    check(key)
