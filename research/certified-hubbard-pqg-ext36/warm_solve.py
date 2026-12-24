"""Original axial-pair augmentation of attributed Hubbard moment relaxation, warm start from ext28."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[v]='1'
import time,resource,json,math,sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from exact_finite import orig,operator_extra
P=Path(__file__).resolve().parent;START=time.time()
def rss():return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
def log(*args):print(f'{time.time()-START:.2f}s',*args,'RSS KiB',rss(),flush=True)
def guard():
 if rss()>1600*1024:raise RuntimeError('memory cap 1600 MiB exceeded')
def basis(L,variant):
 lat=orig.Lattice(L);lat.nn=len(lat.reps)
 _,half,three,prs,tri=orig.local_operators(lat,operator_extra(L,variant))
 R=SimpleNamespace(lat=lat,prs=prs,tri=tri,no=[len(half)]*2+[len(three)]*2)
 S=orig.Solver.__new__(orig.Solver);S.R=R;S.local_bases();return R,S
def geometry():
 old=operator_extra(8,'ext28');new=operator_extra(8,'ext36')
 assert new[:len(old)]==old and len(new)-len(old)==8
 add=new[len(old):];assert len(set(add))==8 and not set(add)&set(old)
 for x in add:
  for op in [(1,0,0,1),(-1,0,0,1),(1,0,0,-1),(-1,0,0,-1),(0,1,1,0),(0,-1,1,0),(0,1,-1,0),(0,-1,-1,0)]:
   p,q,r,s=op;f=lambda a:(p*a[0]+q*a[1],r*a[0]+s*a[1]);assert (f(x[0]),f(x[1])) in add
 return add
def pad(blocks,no):
 out=[]
 for x,n in zip(blocks,no):
  a=np.zeros((x.shape[0],n,n),x.dtype);a[:,:x.shape[1],:x.shape[2]]=x;out.append(a)
 return out
def state_init(S):
 R=S.R
 r28,_=basis(8,'ext28');assert R.prs[:len(r28.prs)]==r28.prs and R.tri[:len(r28.tri)]==r28.tri
 w=np.load(P.parent/'lts_hubbard_finite_broad/L8_U8_nf28_ext28.npz')
 X=w['X'];F=pad([w[f'F{i}'] for i in range(4)],R.no)
 # Numerical dual warm start from certified ext28; old primal ext12 state only a proposal.
 ro,so=basis(8,'ext12');assert R.prs[:len(ro.prs)]==ro.prs and R.tri[:len(ro.tri)]==ro.tri
 ss=np.load(P.parent/'lts_hubbard_dual_extension/solver_state.npz')
 Z=ss['Z'];fz=[ss[f'FZ{i}'] for i in range(len(so.lgroups))]
 assert all(a.shape==(len(ids),U.shape[2],U.shape[2]) for a,(_,ids,U) in zip(fz,so.lgroups))
 full=so.expand(fz);FZ=S.reduce(pad(full,R.no));rho=float(ss['rho'])
 X=S.positive_big(X);F0=[S.positive(x) for x in S.reduce(F)]
 Y=-X/rho;FY=[-x/(rho*S.gam) for x in F0]
 log('warm state',rho,'old prs',len(r28.prs),'new',len(R.prs),'old tri',len(r28.tri),'new',len(R.tri))
 return (0,rho,Z,Y,FZ,FY),X,F0

def advance(s,count,state):
 R,lat,m,mx=s.R,s.R.lat,s.R.lat.m,s.R.mx
 k0,rho,Z,Y,FZ,FY=state
 for it in range(k0+1,k0+count+1):
  tx=s.hx(lat.adjoint(Z-Y-s.C)-R.c/rho)
  tz=s.hz(s.gam*R.local_adjoint(s.expand([z-y-c for z,y,c in zip(FZ,FY,s.LC)])))
  dx,dz=s.step(s.Si@(s.rows(tx,tz)-s.f));x,z=tx-dx,tz-dz
  B=lat.blocks(x[:m],x[m:]);H=1.6*B-.6*Z+Y;Zn=s.positive_big(H)
  du,pr=(s.q4*(Zn-Z)**2).sum(),(s.q4*(B-Zn)**2).sum();Z,Y=Zn,H-Zn
  for i,F in enumerate(s.reduce(R.local(z))):
   H=1.6*F-.6*FZ[i]+FY[i];Fn=s.positive(H)
   du,pr=du+s.gam*(s.lw[i]*(Fn-FZ[i])**2).sum(),pr+s.gam*(s.lw[i]*(F-Fn)**2).sum()
   FZ[i],FY[i]=Fn,H-Fn
  if it%25==0 and it<=700:
   pr,du=rho*math.sqrt(pr),rho*math.sqrt(du);f=1.4 if pr>4*du else 1/1.4 if it%100==0 and du>4*pr else 1
   # Original balancing, bounded rho to avoid an unstable warm start.
   if .0005<=rho*f<=.04:rho,Y,FY=rho*f,Y/f,[y/f for y in FY]
  if it%100==0:
   log('warm ADMM',it,'approx energy',R.c@x,'rho',rho);guard()
  if time.time()-START>650:
   log('bounded time stop',it);break
 return it,rho,Z,Y,FZ,FY

def certify(S,X,F,tag):
 best=-1e10
 for i,(X,F,mu) in enumerate(S.certificate(X,F,stops=(0,3,6,10,15,22,32,48))):
  v=orig.certified_lower(S.R,X,F,mu)
  log('proposal',tag,i,v)
  if v>best:
   best=v;np.savez_compressed(P/f'candidate_{tag}.npz',X=X,mu=mu,**{f'F{i}':x for i,x in enumerate(F)},lower=v)
 return best
def main():
 add=geometry();log('new D4 axial pairs',add)
 R=orig.Relaxation(8,8.,56,operator_extra(8,'ext36'));guard();log('relaxation dimensions',R.mx,R.nz,len(R.f),R.no)
 S=orig.Solver(R);guard();log('solver built')
 state,X,F0=state_init(S);best=certify(S,X,F0,'warm0');rows=[(0,best)]
 for steps in (500,500,500,500,500):
  state=advance(S,steps,state)
  it,rho,Z,Y,FZ,FY=state
  val=certify(S,-rho*Y,[-rho*S.gam*y for y in FY],str(it));rows.append((it,val))
  if val>best:best=val
  (P/'screen.json').write_text(json.dumps(dict(rows=rows,best=best,elapsed=time.time()-START,rss_kib=rss(),sizes=R.no,nz=R.nz,neq=len(R.f)),indent=2))
  if time.time()-START>640:break
 it,rho,Z,Y,FZ,FY=state;np.savez_compressed(P/'final_state.npz',it=it,rho=rho,Z=Z,Y=Y,**{f'FZ{i}':x for i,x in enumerate(FZ)},**{f'FY{i}':x for i,x in enumerate(FY)})
 log('final candidate proposal',best,rows)
if __name__=='__main__':main()
