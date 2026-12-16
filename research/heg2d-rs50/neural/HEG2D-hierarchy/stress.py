# SPDX-License-Identifier: Apache-2.0
"""Compare log amplitudes on a controlled compression of a real configuration."""
from generate import features,dims
from transfer import coeff,test
def probe(label,a):
    import numpy as np
    n,rs,L=dims(label)
    x=np.load('archive/'+label+'.npz')['point'][:,2:2*n+2].reshape(4,n,2)
    scale=np.array([1.,.8,.55,.4,.3,.22,.16,.12,.08,.04])
    y=.5+(x[None]-.5)*scale[:,None,None,None]
    F=features(y.reshape(-1,n,2).copy(),L,rs)[0].reshape(len(scale),4,-1)
    return scale, {k:(F-F[0])@v for k,v in a.items()}
if __name__=='__main__':
    for label in test:
        scale,d=probe(label,coeff)
        print(label)
        for k in ('reference','rounded','M2','M3','M4','bounded'):print(k,d[k].max(1).round(1))
