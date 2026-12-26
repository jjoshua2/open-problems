"""Portable integrity checks. Needs only the research sources, arrays, NumPy and SciPy."""
from hashlib import sha256
from pathlib import Path
import csv
import numpy as np
from bridge_stats import read,compute
from motif import child

def audit():
    if not __debug__:raise RuntimeError('Assertions required')
    with open('bridge-archive.sha256') as f:
        hashes=dict(line.split()[::-1] for line in f)
    assert len(hashes)==12
    for k,digest in hashes.items():assert sha256(Path(k).read_bytes()).hexdigest()==digest
    for n,tag in [(16,'bridge'),(32,'bridge'),(16,'rep')]:
        parts=[np.load(f'{tag}{n}_part{i}.npz') for i in range(4)]
        x,y,r,m=read(n,tag=='rep')
        X=np.concatenate([d['X'] for d in parts])
        assert x.shape==(80,40,8,4) and y.shape==(20,40,8,4)
        assert np.isfinite(x).all() and np.isfinite(y).all()
        assert X.shape==(80,40,6*n)
        for o in [x,y]:assert np.all(abs(o[...,1])==1)
        Y=child(X,r,m)
        for Z in [X,Y]:
            for bit in [1,2]:assert (np.count_nonzero(Z&bit,axis=-1)==42*(n//16)).all()
        l=np.arange(6*n)
        nbr=np.stack([((l//n+s)%6)*n+l%n for s in [-1,1]]+
                     [(l//n)*n+(l+s)%n for s in [-1,1]],1)
        for w,meta in zip(X[r,np.arange(40)].reshape(-1,6*n),m.reshape(-1,5)):
            deg,s,i,j,b=meta
            assert b in (1,2) and j in nbr[i]
            assert s==(-1)**np.count_nonzero(w[min(i,j)+1:max(i,j)]&b)
            assert deg==sum(np.count_nonzero(((w[:,None]&bit)>0)&((w[nbr]&bit)==0)) for bit in [1,2])
        a=parts[0]['accept'][-80:]
        assert np.array_equal(X[1:][~a[1:]],X[:-1][~a[1:]])
        assert max(float(d['err']) for d in parts)<1.e-7
        print(tag,n,'all fillings, rejected endpoints, hop counts, signs and adjacency passed',flush=True)
    for n,tag in [(16,'bridge'),(16,'rep'),(16,'pool'),(32,'bridge')]:
        with open(f'{tag}{n}_stats.csv') as f:saved=list(csv.DictReader(f))
        values=compute(n,tag)
        assert len(values)==len(saved)==60
        for old,new in zip(saved,values):
            for k,v in new.items():
                if v is None or isinstance(v,str):assert (v or '')==old[k]
                else:assert abs(v-float(old[k]))<1e-11
    print('All 240 comparisons reproduced.')
if __name__=='__main__':audit()
