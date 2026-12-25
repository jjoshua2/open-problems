import numpy as np, hubbf as H, cells as J, mf
l=H.Lattice(16,16); L=256
for lam,m1 in ((8,-.5),(8,-.8),(4,-.5)):
    p=list(J.MF0); p[5]=m1; A=mf.hmf(l,p,lam,-.5); hu,hd=A[:L,:L],-A[L:,L:]; hm=np.diag(np.diag(hu-hd)/2); e=np.linalg.eigvalsh(np.block([[(hu+hd)/2,hm],[hm,(hu+hd)/2]]))
    print(lam,m1,{n:round(e[2*n]-e[2*n-1],3) for n in range(104,125)})
