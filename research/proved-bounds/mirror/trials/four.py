"""4x4 with a small operator set: solver values without and with the mirror blocks.

    python3 four.py 4 small 1/2,0 450
"""
import os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np, certify, solve, relax, copy
from reduce import reduce
from fractions import Fraction
from mirror import mirrors
L=int(sys.argv[1]); small=sys.argv[2]=='small'; exact={(6,'0'):-0.678872,(6,'1/2'):-0.503810,(4,'0'):-0.701780200527,(4,'1/2'):-0.528620209462}
its=int(sys.argv[4])
def solve_it(P,w=None,sched=((3e-2,1),(1e-2,1),(3e-3,1),(1e-3,1))):
    S=solve.Solver(P)
    for i,(rho,n) in enumerate(sched):
        if i: S.change(rho); w=S.w
        S.rho=rho; S.run(its,memory=20,every=its,w=w,log=lambda *a,**k:None)
        Z,lam=S.result(); r=solve.floor(P,Z,lam)[1]; print('   rho',rho,'energy %.6f dual %.6f'%(P.c@S.y,r[0]),round(time.time()-t),'s',flush=True)
    return S
for v in sys.argv[3].split(','):
    t=time.time()
    P=certify.problem('square',L,v,choose=[],small=small); S=solve_it(P); print(L,v,'none',exact.get((L,v)),flush=True)
    M=mirrors(P); Q=copy.copy(P); Q.families=M; Q.weights=[m.star/m.total for m in M]
    for m,G in zip(M,Q.blocks_of(S.y)):
        e=[np.linalg.eigvalsh(g) for g in G]
        print('  source',m.source,'kind',m.kind,'spins',sorted({m.block.ops[j][0] for j,_ in m.members}),'n',m.n,'least %.4f'%min(x[0] for x in e),'largest %.3f'%max(x[-1] for x in e),'below -1e-3:',sum((x<-1e-3).sum() for x in e),'weighted negative sum %.4f'%(sum(s*x[x<0].sum() for x,s in zip(e,m.star))/m.total),flush=True)
    P=certify.problem('square',L,v,small=small); S=solve_it(P); print(L,v,'all',exact.get((L,v)),round(time.time()-t),'s',flush=True)
