import build,sys,pickle,time,solve,numpy as np
from build import *
spec=eval(sys.argv[2]); P=build.custom(6,"1/2",spec,log=lambda *a,**k:None); S=solve.Solver(P)
t=time.time()
old=pickle.load(open("runs/%s.pkl"%sys.argv[1],"rb"))
for plan in eval(sys.argv[3]):
    w=build.embed(P,S,old,plan[0][0]); 
    for i,(rho,n) in enumerate(plan):
        if i: S.change(rho); w=S.w
        S.rho=rho; S.run(n,memory=20,every=10**9,w=w,log=lambda *a,**k:None)
        Z,lam=S.polish(*S.result(),200); r=solve.floor(P,*S.result())[1]
        print(rho,n,"primal %.6f dual %.6f floor %.6f"%(P.c@S.y,r[0],S.repair(Z,lam)[0]),"%.0fs"%(time.time()-t),flush=True)
