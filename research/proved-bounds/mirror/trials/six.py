"""Full operator set: solve without mirror blocks, print how negative they are, then go on with them.

    python3 six.py 6 1/2
"""
import os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np, certify, solve, relax, copy, pickle
from mirror import mirrors
L=int(sys.argv[1]); v=sys.argv[2]; t=time.time()
P=certify.problem('square',L,v,choose=[]); print([b.n for b in P.blocks],len(P.keys),round(time.time()-t),flush=True)
S=solve.Solver(P); w=None
quiet=lambda *a,**k: None
def stage(S,rho,n,w,tag):
    if w is not None and S.rho!=rho: S.change(rho); w=S.w
    S.rho=rho; S.run(n,memory=20,every=n,w=w,log=quiet)
    Z,lam=S.result(); r=solve.floor(P,Z,lam)[1]
    print(tag,'rho',rho,'energy %.6f dual %.6f'%(P.c@S.y,r[0]),round(time.time()-t),'s',flush=True)
    return S.w
def negative(P,y,tag):
    M=mirrors(P); Q=copy.copy(P); Q.families=M; Q.weights=[m.star/m.total for m in M]
    G=Q.blocks_of(y)
    for m,g in zip(M,G):
        e=[np.linalg.eigvalsh(x) for x in g]
        print('  ',tag,'source',m.source,'kind',m.kind,'odd',max(relax.NORM[m.block.ops[j][0]] for j,_ in m.members),'n',m.n,'least %.4f'%min(x[0] for x in e),'largest %.2f'%max(x[-1] for x in e),'negative',sum((x<-1e-3).sum() for x in e),'sum %.4f'%(sum(s*x[x<0].sum() for x,s in zip(e,m.star))/m.total),flush=True)
    return M,G
for rho,n in ((3e-2,150),(1e-2,250),(3e-3,300),(1e-3,300)): w=stage(S,rho,n,w,'none')
np.save('/tmp/rp_y_%d_%s.npy'%(L,v.replace('/','-')),S.y); pickle.dump((S.w,S.rho,S.y,S.s,S.u),open('/tmp/rp_w_%d_%s.pkl'%(L,v.replace('/','-')),'wb'))
M,G=negative(P,S.y,'before')
old=S; P.add(M); S=solve.Solver(P); S.rho=1e-3
g=np.concatenate([x.ravel() for b in G for x in b]); w=np.concatenate([old.w,g]); S.w=w; S.s=np.concatenate([old.s,g]); S.u=np.concatenate([old.u,0*g])
for rho,n in ((3e-3,250),(1e-3,300)): w=stage(S,rho,n,w,'with')
