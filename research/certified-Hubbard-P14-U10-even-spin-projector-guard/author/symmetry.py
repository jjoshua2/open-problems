import numpy as np,json
from fractions import Fraction as F
from pathlib import Path
q=np.fromfile('q-full.i64',dtype='<i8').reshape(1001,1001);X=np.fromfile('X-full.i64',dtype='<i8').reshape(1001,1001)
assert np.array_equal(q,q.T) and np.array_equal(X,X.T)
a=[l.split() for l in open('parent-ticks.tsv')];assert len(a)==146 and all(x[1:]==y[1:] for x,y in zip(a[:73],a[73:]))
d=[l.split() for l in open('base-diags.tsv')];assert len(d)==146146 and all(x[1:]==y[1:] for x,y in zip(d[:73073],d[73073:]))
# identical label-relative diagonal and single-spin signed adjacency; transpose exchanges moving species.
ad=np.loadtxt('adj.tsv',dtype=np.int64);assert ad.shape==(6160,3)
L=F('-58380106804041/5840632020992');U=F('-994509395969/100000000000');T=2**20
g=((U-L)*T).__ceil__()+1;assert L+F(g,T)>U
Path('target.json').write_text(json.dumps(dict(L=str(L),U=str(U),g_tick=g,g=str(F(g,T)),even_target=str(L+F(g,T)),q_swap=True,X_swap=True,d_swap=True,base_diag_swap=73073,physical_spin_wedge_sign=1),indent=2)+'\n')
