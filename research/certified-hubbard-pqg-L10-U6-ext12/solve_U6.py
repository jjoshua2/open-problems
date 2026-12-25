"""Warm finite-sector transfer of axial ext36 moment structure; numerical proposal only."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[v]='1'
import time,json,math,resource,sys
from pathlib import Path
import numpy as np
from exact_finite import orig,operator_extra
import phsym
P=Path(__file__).resolve().parent;START=time.time()
def rss():return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
def log(*x):print(f'{time.time()-START:.2f}s',*x,'RSS KiB',rss(),flush=True)
def guard():
 if rss()>2300*1024:raise RuntimeError('memory cap')
def initialize(S,U):
 R=S.R
 rich=np.load(P.parent/'lts_hubbard_L10_U4_ext12_continue/ext12_U4_state_1000.npz')
 same=np.load(P.parent/'lts_hubbard_L10_couplings/U6_state.npz')
 a=np.load(P.parent/'lts_hubbard_L10_couplings/U6_800.npz')
 # U4 continuation residual ratio suggested lowering numerical rho from .012
 # to .008; keep real dual multipliers unchanged while rescaling.
 rho=.008;Z=same['Z'];FZ=[rich[f'FZ{i}'] for i in range(len(S.lgroups))]
 X=S.positive_big(a['X']);Y=-X/rho
 old=orig.local_operators(R.lat,operator_extra(10,'minimal'))
 assert R.prs[:len(old[3])]==old[3] and R.tri[:len(old[4])]==old[4]
 F=[]
 for i,n in enumerate(R.no):
  x=a[f'F{i}'];z=np.zeros((x.shape[0],n,n),x.dtype);z[:,:x.shape[1],:x.shape[2]]=x;F.append(z)
 FYmin=[-S.positive(x)/(rho*S.gam) for x in S.reduce(F)]
 FYrich=[rich[f'FY{i}']*float(rich['rho'])/rho for i in range(len(S.lgroups))]
 FY=[.5*(m+r) for m,r in zip(FYmin,FYrich)]
 assert Z.shape==Y.shape==S.C.shape
 assert all(z.shape==y.shape==c.shape for z,y,c in zip(FZ,FY,S.LC))
 log('warm seed: U6 minimal same-sector global primal and projected dual; U4 ext12 local primal; half blend of padded U6 and rescaled U4 ext12 local dual','rho',rho)
 return 0,rho,Z,Y,FZ,FY
def advance(s,count,state):
 R,lat,m,mx=s.R,s.R.lat,s.R.lat.m,s.R.mx;k0,rho,Z,Y,FZ,FY=state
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
  if it%25==0:
   pr,du=rho*math.sqrt(pr),rho*math.sqrt(du);f=1.4 if pr>4*du else 1/1.4 if it%100==0 and du>4*pr else 1
   if .0005<=rho*f<=.04:rho,Y,FY=rho*f,Y/f,[y/f for y in FY]
  if it%100==0:log('iteration',it,'approx energy',R.c@x,'rho',rho,'scaled primal residual',pr,'scaled dual residual',du);guard()
 return it,rho,Z,Y,FZ,FY
def certify(S,state,U):
 it,rho,Z,Y,FZ,FY=state;best=-10
 for i,(X,F,mu) in enumerate(S.certificate(-rho*Y,[-rho*S.gam*y for y in FY],stops=(0,3,6,10,15,22,32,48))):
  v=orig.certified_lower(S.R,X,F,mu);log('proposal',U,it,i,v)
  if v>best:
   best=v;np.savez_compressed(P/f'ext12_U{U}_{it}.npz',X=X,mu=mu,**{f'F{i}':x for i,x in enumerate(F)},lower=v)
 return best
def main():
 U=int(sys.argv[1]);assert U==6
 R=orig.Relaxation(10,float(U),100,operator_extra(10,'ext12'));guard();log('dimensions',R.mx,R.nz,len(R.f),R.no)
 S=orig.Solver(R);guard();log('solver built')
 state=initialize(S,U);rows=[]
 for count in (500,500):
  state=advance(S,count,state)
  it,rho,Z,Y,FZ,FY=state
  np.savez_compressed(P/f'ext12_U{U}_state_{it}.npz',it=it,rho=rho,Z=Z,Y=Y,**{f'FZ{i}':x for i,x in enumerate(FZ)},**{f'FY{i}':x for i,x in enumerate(FY)})
  val=certify(S,state,U);rows.append((state[0],val))
 best=max(rows,key=lambda r:r[1])
 out=dict(U=U,L=10,nf=50,rows=rows,best_step=best[0],proposal=best[1],elapsed=time.time()-START,rss_kib=rss(),no=R.no,nz=R.nz,neq=len(R.f))
 (P/f'ext12_U{U}_screen.json').write_text(json.dumps(out,indent=2));print(json.dumps(out),flush=True)
if __name__=='__main__':main()
