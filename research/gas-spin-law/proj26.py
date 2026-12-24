"""26 electrons, rs 30: spin law of states with worse and better zeros, and of their fixed-node projection."""
import os,sys,time
os.environ['PARENT26']='/home/user/fnw/par';sys.path[:0]=['/home/user/fnw','/home/user/work']
import numpy as np,fn,plike as Q,spins as S,core
name=sys.argv[1];seed=int(sys.argv[2]);s=fn.load('nodes/params-26_30.npz')
if name=='plane': s=s.copy(kind=0)
if name=='patunz': s=s.copy(c=np.zeros(64))
t=time.time();pops=16;nw=24;tau=20.;nm='square_26_P_13_13_30';inst=core.instance(nm);C=core.cell(inst)
b=np.load('banks/square_26_P_13_13_30.npz')['x'].astype(float).reshape(-1,52);x=s.vmc(b[np.random.default_rng(seed).choice(len(b),pops*nw)],seed,300,1,1,.13)[0]
xs,o,a=s.vmc(x[:,0],seed+1,0,8,25,.13);V=xs.reshape(pops,-1,26,2);ev=fn.mean_se(o[:,:,4])
D=[];E=[]
for p in range(pops):
    y=V[p][np.random.default_rng(p).choice(len(V[p]),nw)].reshape(-1,52);y,st=fn.dmc(s,y,seed+100+p,tau,ev[0]-30,125,1);R=[]
    for k in range(8): y,st=fn.dmc(s,y,seed+1000*k+p+500,tau,ev[0]-40,0,20);R.append(y.copy());E.append(st[:,0].mean())
    D.append(np.concatenate(R))
D=np.array(D).reshape(pops,-1,26,2);E=np.array(E).reshape(pops,-1).mean(1)
print(f'{name} E vmc {ev[0]:.1f}+-{ev[1]:.1f} fn {E.mean():.1f}+-{E.std()/4:.1f} t={time.time()-t:.0f}s',flush=True)
q=S.gvec(C,4.6);u,sh=S.shells(q);sg=np.r_[np.ones(13),-np.ones(13)];r={}
for lab,X in (('vmc',V),('mixed',D)):
    w=np.stack([np.stack([S.sk(X[p],np.tile(sg,(X.shape[1],1)),q)[:,h].mean() for h in sh]) for p in range(pops)])
    c=np.stack([np.stack([S.sk(X[p],None,q)[:,h].mean() for h in sh]) for p in range(pops)])
    Z=Q.data(nm,0,maxc=3200,X=X);al,_=Q.fit(Z);J=np.array([Q.fit(np.delete(Z,[g],0))[0][0] for g in range(pops)]);r[lab]=(al[0],w,c)
    print(f'  {lab:6s} alpha {al[0]:.3f}+-{(15/16*((J-J.mean())**2).sum())**.5:.3f}  peak S_s(2.507) {w[:,7].mean():.3f}+-{w[:,7].std()/4:.3f}  S_s(.695) {w[:,0].mean():.3f}+-{w[:,0].std()/4:.3f}  max S_c {c.mean(0).max():.3f}+-{c.std(0)[c.mean(0).argmax()]/4:.3f}',flush=True)
np.savez(f'/home/user/work/out/proj26_{name}_{seed}.npz',u=u,vs=r['vmc'][1],ms=r['mixed'][1],vc=r['vmc'][2],mc=r['mixed'][2],V=V.astype('f4')[:,::2],D=D.astype('f4')[:,::2])
