"""An independent test of the averaging step: on a 20-site ring, exact diagonalisation gives <h> = E0 / N for the
certificate h of the J2 = 3/5 chain, commutators included.  usage: python3 check_average.py"""
import json
import numpy as np, proof
from optimize import Problem, as_swaps
from fractions import Fraction as Fr
from itertools import combinations
from scipy.sparse.linalg import eigsh, LinearOperator
N=20; c=json.load(open('certificates/c3-5_16_r9.json')); J2=.6
a=np.array(list(combinations(range(N),N//2))); st=np.sort((1<<a).sum(1)).astype(np.int64); ix=np.zeros(1<<N,np.int32); ix[st]=np.arange(len(st))
def sw(v,s): # apply permutation given as successive swaps on configurations
    x=st.copy()
    for i,j in s:
        t=((x>>i)^(x>>j))&1; x^=(t<<i)|(t<<j)
    return v[ix[x]]
H=lambda v: sum(J*(sw(v,[(i,(i+d)%N)])/2-v/4) for d,J in((1,1),(2,J2)) for i in range(N))
e,v=eigsh(LinearOperator((len(st),)*2,matvec=lambda v:H(v.ravel())),k=2,which='SA',tol=1e-10); print('ring energies per site',e/N)
P=Problem(proof.COUPLINGS['chain']('3/5'),[tuple(p) for p in c['cluster']],triple=False)
W,k=proof.exact_weights(P,c); x=v[:,0]
print('terms',len(W),'<h> =',sum(float(w)*(x@sw(x,as_swaps(dict(m)))) for m,w in W.items())+float(k), 'bound',float(Fr(c['bound'])))
