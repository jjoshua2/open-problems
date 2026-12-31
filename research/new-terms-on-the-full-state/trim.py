"""trim.py COST.npz: cost per unit weight of the mixtures of cost2.py without the m largest samples"""
import sys,numpy as np
A=np.load(sys.argv[1]); f,h,w,k=A['f'].copy(),A['h'].copy(),A['w'],A['kinds']; u=1e6/int(A['n']); w=w/w.sum(); h-=(w@h[:,0])*f; mu=w@f; f[:,1:]-=mu[1:]; h[:,1:]-=np.outer(h[:,0],mu[1:]); N=len(w); print(N,'samples')
for j in range(1,f.shape[1]):
    t=N*w*f[:,j]*h[:,j]*u/(w@f[:,j]**2); o=np.argsort(-abs(t)); print(f'{k[j-1]:9s}',*['without %d: %.0f+-%.0f '%(m,t[o[m:]].sum()/N,t[o[m:]].std()/np.sqrt(N)) for m in (0,1,2,4,8)])
