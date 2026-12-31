"""The control for six.py: the same number of further steps without mirror blocks.

    python3 six_without.py 6 1/2
"""
import os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np, certify, solve, pickle
L=int(sys.argv[1]); v=sys.argv[2]; t=time.time()
P=certify.problem('square',L,v,choose=[]); S=solve.Solver(P)
w,rho,y,s,u=pickle.load(open('/tmp/rp_w_%d_%s.pkl'%(L,v.replace('/','-')),'rb')); S.w,S.rho,S.y,S.s,S.u=w,rho,y,s,u
for rho,n in ((3e-3,250),(1e-3,300)):
    if S.rho!=rho: S.change(rho); w=S.w
    S.rho=rho; S.run(n,memory=20,every=n,w=w,log=lambda *a,**k: None); w=S.w
    Z,lam=S.result(); r=solve.floor(P,Z,lam)[1]
    print('none, continued: rho',rho,'energy %.6f dual %.6f'%(P.c@S.y,r[0]),round(time.time()-t),'s',flush=True)
