"""Further steps of eight.py from its saved state."""
import sys,time; sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..'))
import numpy as np, certify, solve, pickle
t=time.time(); P=certify.problem('square',8,'1/2'); S=solve.Solver(P)
S.w,S.rho,S.y,S.s,S.u,S.nu=pickle.load(open('/tmp/rp8_half.pkl','rb')); w=S.w; print('ready',round(time.time()-t),flush=True)
for n in (90,90,90):
    S.run(n,memory=20,every=n,w=w,log=lambda *a,**k: None); w=S.w
    Z,lam=S.result(); r=solve.floor(P,Z,lam)[1]
    print('with: rho',S.rho,'steps',n,'energy %.6f dual %.6f'%(P.c@S.y,r[0]),round(time.time()-t),'s',flush=True)
    print('   size of Z per block:',[(f.source,'mirror' if f not in P.blocks else 'Gram',f.n,round(float(sum(s*np.trace(z) for s,z in zip(f.star,Zb))/f.total),4)) for f,Zb in zip(P.families,Z)],flush=True)
    pickle.dump((S.w,S.rho,S.y,S.s,S.u,S.nu),open('/tmp/rp8_half.pkl','wb'))
