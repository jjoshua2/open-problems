import numpy as np, glob, sys
def hill(e,k):
    d=np.sort(np.abs(e-np.median(e)))[::-1]; return k/np.log(d[:k]/d[k]).sum()
for cell,N in (("pyrochlore-3x3x3_432",432),("pyrochlore-4x4x4_256",256)):
    E=[];print(cell)
    for f in sorted(glob.glob(f"/tmp/l/a/{cell}_*.npz")):
        o=np.load(f)["o"][...,4]/N; C,n=o.shape; m=o.mean(1); q=o[:,n//4:]
        print(f[-6:-4],o.shape,"%.6f(%.0f)"%(m.mean(),m.std(ddof=1)/C**.5*1e6),"after cut %.6f"%q.mean(),"stored %.6f random %.6f(%.0f)"%(q[:16].mean(),q[16:].mean(),q[16:].mean(1).std(ddof=1)/4*1e6)); E.append(q)
    n=min(e.shape[1] for e in E); S=np.array([e.shape[0]*0+1 for e in E]); M=np.concatenate([e.mean(1) for e in E]); g=np.concatenate([[1]*16+[0]*16]*len(E)); e=np.concatenate([e.ravel() for e in E])
    se=lambda y:y.std(ddof=1)/len(y)**.5
    # blocking error over time blocks within chains
    A=np.concatenate([x[:,-n:] for x in E]); 
    for b in (1,10,30,100,300): 
        y=A[:,:n//b*b].reshape(len(A),-1,b).mean(2); print("  block",b,"%.1f"%(se(y.ravel())*1e6),end="")
    print(); T=np.array_split(A,8,1); print("  time eighths"," ".join("%.6f"%t.mean() for t in T))
    print("  ALL %.6f(%.1f)"%(M.mean(),se(M)*1e6),"stored %.6f(%.1f) random %.6f(%.1f)"%(M[g==1].mean(),se(M[g==1])*1e6,M[g==0].mean(),se(M[g==0])*1e6),"samples",e.size,"varN %.4f"%(e.var()*N),"hill 0.1%% %.2f 1%% %.2f"%(hill(e,e.size//1000),hill(e,e.size//100)),"max share %.4f"%(((e-e.mean())**2).max()/((e-e.mean())**2).sum()))
