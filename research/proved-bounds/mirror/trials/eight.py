"""8x8 with mirror blocks, started from the certificate without them (../../squares, stronger set).

    python3 eight.py 1/2 "((3e-3,150),(1e-3,250))" state.pkl
"""
import os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np, certify, solve, proof, pickle
from reduce import project, restore
v=sys.argv[1]; stages=eval(sys.argv[2]); out=sys.argv[3]; t=time.time()
P=certify.problem('square',8,v); print('set up',[f.n for f in P.families],len(P.keys),round(time.time()-t),flush=True)
S=solve.Solver(P); print('factor',round(time.time()-t),flush=True)
d=np.load('/tmp/newsq2/certificates/%s.npz'%certify.name('square',8,v)); z=d['z']*float(d['grid']); i=0; Z=[]
for b in P.families:
    Z.append([])
    for W in b.real:
        m=np.zeros((W.shape[1],)*2)
        if b in P.blocks:
            q=np.tril_indices(len(m)); m[q]=z[i:i+len(q[0])]; i+=len(q[0]); m=m+np.tril(m,-1).T
        Z[-1].append(m)
assert i==len(z); lam=project(P,d['lam'])
print('stored floor',solve.floor(P,Z,lam)[0],flush=True)
S.flat_const=S.flat(S.const); rho=stages[0][0]; w=-S.flat(Z)/rho; S.rho=rho
for k,(rho,n) in enumerate(stages):
    if S.rho!=rho: S.change(rho); w=S.w
    S.rho=rho; S.run(n,memory=20,every=n,w=w,log=lambda *a,**k: None); w=S.w
    Z2,lam2=S.result(); r=solve.floor(P,Z2,lam2)[1]
    print('with: rho',rho,'steps',n,'energy %.6f dual %.6f'%(P.c@S.y,r[0]),round(time.time()-t),'s',flush=True)
    pickle.dump((S.w,S.rho,S.y,S.s,S.u,S.nu),open(out,'wb'))
