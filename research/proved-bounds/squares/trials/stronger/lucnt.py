import sys,time,build,numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sla
from build import *
for o in sys.argv[1:]:
    P=build.custom(6,"1/2",eval(o),log=lambda *a,**k:None)
    M0=0;used=0
    for b,A in zip(P.blocks,P.A):
        c=np.bincount(b.gather.ravel(),minlength=A.shape[0]).astype(float); n=A.shape[1]
        if b.kind==0: M0=M0+A.T@sp.diags(c)@A
        else:
            A1=A[c>0]; q=A1.copy(); q.sum_duplicates()
            h=(q@np.random.default_rng(0).normal(size=n)); u=np.unique(np.round(np.abs(h),9)); print("gs rows",A1.shape,"unique",len(u),"nnz/row",q.nnz/q.shape[0])
    M0=M0.tocsc()[1:,1:]; dg=M0.diagonal(); print(o,"moments",len(P.keys),"gs only",(dg==0).sum(),"diag",np.percentile(dg[dg>0],[0,10,50,90]))
    for nm in ("MMD_AT_PLUS_A",):
        t=time.time(); lu=sla.splu(M0+sp.diags(np.where(dg==0,1.,1e-9)).tocsc(),permc_spec=nm,diag_pivot_thresh=0,options=dict(SymmetricMode=True)); print(" M0 nnz",M0.nnz,"lu",lu.nnz,"%.1fs"%(time.time()-t))
