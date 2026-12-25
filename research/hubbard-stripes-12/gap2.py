import numpy as np, hubbf as H, pbf, cells as J, mf
for lam,(lx,ly,n) in ((12,(6,24,66)),(12,(8,24,88)),(12,(8,48,176)),(12,(6,48,132)),(8,(6,16,44)),(8,(8,48,176))):
    l=H.Lattice(lx,ly); L=lx*ly; A=mf.hmf(l,J.MF0,lam,-.5); hu,hd=A[:L,:L],-A[L:,L:]; hm=np.diag(np.diag(hu-hd)/2); M=np.block([[(hu+hd)/2,hm],[hm,(hu+hd)/2]]); e,v=np.linalg.eigh(M); m=2*n; X=v[:,:m]; d=(X**2).sum(1); s=(X[:L]*X[L:]).sum(1)*2; print(lam,(lx,ly,n),'gap',round(e[m]-e[m-1],4),'density by row',np.round((d[:L]+d[L:])[:lam],3),'moment',np.round(np.abs(s[:lam]),2))
