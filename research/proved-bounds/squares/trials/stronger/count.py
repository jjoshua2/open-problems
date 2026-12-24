import sys,time,json
import relax,solve,certify
kw=json.loads(sys.argv[1]) if len(sys.argv)>1 else {}
t=time.time();P=certify.problem("square",6,"1/2",**kw);print(len(P.keys),P.B.shape,time.time()-t)
S=solve.Solver(P);print("solver",time.time()-t,"lu",S.lu.L.nnz)
import resource;print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
