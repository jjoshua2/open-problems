import numpy as np, sys, json
from common import *
# step.py evalbin params_in lam radius params_out [maskname]
ev=read_eval(sys.argv[1]); E=ev[:,0]; O=ev[:,3:]
th=np.loadtxt(sys.argv[2]); theta,cap=th[:35],th[35]
lam=float(sys.argv[3]); radius=float(sys.argv[4]); out=sys.argv[5]
maskname=sys.argv[6] if len(sys.argv)>6 else 'all'
masks={'all':np.ones(35,bool),'p+c3':np.array([False]*16+[True]*19),
 'c3':np.array([False]*20+[True]*15),'eta+p+c3':np.array([False]*8+[True]*27),
 'u+p+c3':np.array([True]*8+[False]*8+[True]*19)}
mask=masks[maskname]
sd=O.std(0); Os=(O-O.mean(0))/sd; S=np.cov(Os.T)
F=np.array([np.cov(Os[:,k],E)[0,1] for k in range(35)])
d=np.zeros(35); d[mask]=np.linalg.solve(S[np.ix_(mask,mask)]+lam*np.eye(mask.sum()),-F[mask])
norm=np.sqrt(d@S@d); theta_new=theta+d*(radius/norm)/sd
write_params(out,theta_new,cap)
np.savez(out+'.npz',u_par=theta_new[:8],eta_par=theta_new[8:16],p=theta_new[16:20],c3=theta_new[20:35],
         u_anti=np.zeros(8),eta_anti=np.zeros(8),tcap=np.array(cap))
print(out,'lam',lam,'radius',radius,'mask',maskname,'bankE',E.mean()/21*1e6)
print('p',theta_new[16:20]); print('c3',theta_new[20:35])
