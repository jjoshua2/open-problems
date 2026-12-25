import numpy as np, hubbf as H, pbf, cells as J, mf
for (lx,ly,n) in ((6,48,132),(8,48,176),(6,16,44),(8,48,168)):
    l=H.Lattice(lx,ly); L=lx*ly; A=mf.hmf(l,J.MF0,8,-.5); hu,hd=A[:L,:L],-A[L:,L:]; hm=np.diag(np.diag(hu-hd)/2); e,v=np.linalg.eigh(np.block([[(hu+hd)/2,hm],[hm,(hu+hd)/2]])); m=2*n; print((lx,ly,n),'around',np.round(e[m-8:m+8]-e[m-1],4))
