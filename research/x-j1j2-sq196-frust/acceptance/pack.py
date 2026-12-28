"""Materialize the frozen candidate, deriving bonds independently of the sampler."""
import hashlib
from pathlib import Path
import sys
import numpy as np


def pack(path):
    if hashlib.sha256(Path(path).read_bytes()).hexdigest()!='bbd4348f96d2108b06b42c7f7692820d3bde21db2c5fb0ccd0696ee186b2d81c':
        raise ValueError('unexpected seed checkpoint')
    z=np.load(path)
    t,m,_,s,w=z['tw'][:5]
    i=np.arange(196)
    a,b=i//14,i%14
    def distance(x):
        d=abs(x[:,None]-x)
        return np.minimum(d,14-d)
    r2=distance(a)**2+distance(b)**2
    K=1.*(r2==1)+.6*(r2==2)
    return dict(f=z['f'],K=K,t=.8*t,m=m,s=.64*s,w=w)


if __name__=='__main__':
    np.savez_compressed(sys.argv[2],**pack(sys.argv[1]))
