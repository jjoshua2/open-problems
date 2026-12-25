import sys; sys.dont_write_bytecode=True
sys.path.insert(0,'../..')
import certify,time
from proof import *
for L in (4,6):
    t=time.time(); P=certify.problem('square',L,'1/2')
    print(L,'keys',len(P.keys),'eq',P.B.shape,[ (b.n,len(b.k),A.shape,A.nnz) for b,A in zip(P.blocks,P.A)],time.time()-t)
import resource; print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e3,'MB')
