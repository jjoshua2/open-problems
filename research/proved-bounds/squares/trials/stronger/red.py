import build,sys,time,solve
from build import *
for o in sys.argv[1:]:
    t=time.time(); P=custom(6,"1/2",eval(o),log=lambda *a,**k:None); t1=time.time()
    print(o); reduce(P); t2=time.time(); S=solve.Solver(P); t3=time.time()
    w=S.flat(S.const); S.flat_const=w
    for i in range(10): w=S.step(w,1.5)
    print(" build %.0f reduce %.0f factor %.0f step %.3f"%(t1-t,t2-t1,t3-t2,(time.time()-t3)/10),"lu",S.lu.nnz,"%.2f GB"%(__import__("resource").getrusage(0).ru_maxrss/1e6),flush=True)
