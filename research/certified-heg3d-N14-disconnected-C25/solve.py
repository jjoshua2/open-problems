import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh
import math,sys,gzip,json
p=sys.argv[1]
td=np.fromfile(p+'/kinetic_C25.bin',dtype='<i4')
r=np.fromfile(p+'/entries_C25.bin',dtype=[('row','<i4'),('col','<i4'),('value','<f8')])
V=coo_matrix((r['value'],(r['row'],r['col'])),shape=(len(td),len(td))).tocsr()
del r
assert (V-V.T).nnz==0
print('dim',len(td),'nnz',V.nnz,flush=True)
T=diags(td.astype(float),format='csr');N=14
rs=float(sys.argv[2]);L=(4*math.pi*N/3)**(1/3)*rs
H=2*math.pi**2/L**2*T+1/(math.pi*L)*V
del V,T
v0=np.random.default_rng(20261224).normal(size=len(td))
e,v=eigsh(H,k=1,which='SA',tol=2e-10,v0=v0)
res=np.linalg.norm(H@v[:,0]-e[0]*v[:,0])/N
E=e[0]/N-2.837297479480619/(2*L)
print('rs',rs,'E',E,'residual',res,flush=True)
np.savetxt('coeff_'+sys.argv[3]+'.txt',v[:,0],fmt='%.17g')
