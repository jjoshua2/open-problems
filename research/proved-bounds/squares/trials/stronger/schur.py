import build,relax,solve,numpy as np
for kw in (dict(triples=2),dict()):
    P=build.problem(6,"1/2",log=lambda *a,**k:None,**kw); S=solve.Solver(P)
    s=S.Bs@S.MB; w=np.linalg.eigvalsh((s+s.T)/2); print(kw,"equalities",len(w),"dropped by rcond 1e-10",(abs(w)<1e-10*abs(w).max()).sum(),"spectrum",np.round(np.log10(np.maximum(abs(w),1e-30)),1))
    G=(P.B@P.B.T).toarray(); print(" exact rank",np.linalg.matrix_rank(G))
