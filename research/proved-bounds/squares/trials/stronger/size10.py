import build,sys,time,solve,resource
from build import *
t=time.time(); P=custom(10,"1/2",mk(nn(5),q1=has(SQ,L4,T4,Z4))["spec"],log=lambda *a,**k:None); print("build %.0fs"%(time.time()-t),flush=True)
reduce(P); S=solve.Solver(P); print("setup %.0fs"%(time.time()-t),[b.n for b in P.blocks],"lu",S.lu.nnz); w=S.flat(S.const); S.flat_const=w
t=time.time()
for i in range(8): w=S.step(w,1.5)
print("step %.2f s, %.2f GB"%((time.time()-t)/8,resource.getrusage(0).ru_maxrss/1e6))
