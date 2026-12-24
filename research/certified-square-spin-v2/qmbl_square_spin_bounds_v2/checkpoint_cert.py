"""Freeze optimizer checkpoint into integer witness and verify it."""
import json,sys
import numpy as np
from scipy.sparse.linalg import eigsh
from scipy.sparse import eye
from fractions import Fraction as F
from expand import A,w,matrix,validate,certify,N
z=json.load(open(sys.argv[1]));fs=z['forms'];validate(fs);q=100000;W=w.W;target=np.array([24*q if g==(0,1) else 0 for g in w.groups]);p=np.rint(np.array(z['p'])*q).astype(np.int64)
for k in range(len(W)):
 ii=np.where(W[k])[0];i=ii[np.argmin(w.counts[ii])];d=int(target[k]-W[k]@p[:len(A)]);assert d%w.counts[i]==0;p[i]+=d//w.counts[i]
assert np.array_equal(W@p[:len(A)],target);M=sum(int(x)*a for x,a in zip(p,A+[matrix(f) for f in fs]));e=eigsh(M.astype(float),k=1,which='SA',v0=np.random.default_rng(905).standard_normal(N),tol=1e-10,return_eigenvectors=False)[0];c=int(np.floor(e))-600;print('proposal',F(c,48*q),float(F(c,48*q)),flush=True);assert F(c,48*q)>F(-337691,480000)
json.dump({'p':p.tolist(),'forms':fs,'c':c,'q':q},open(sys.argv[2],'w'));certify(M-c*eye(N,dtype=np.int64,format='csr'));print('PROVEN',F(c,48*q),flush=True)
