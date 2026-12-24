"""Direct ext36+PH finite lower search on actual small square Hubbard benchmarks."""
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
 if rss()>1400*1024:raise RuntimeError('memory cap')
def pad(F,no):
 out=[]
 for x,n in zip(F,no):
  a=np.zeros((x.shape[0],n,n),x.dtype);a[:,:x.shape[1],:x.shape[2]]=x;out.append(a)
 return out
def initialize(S,L,U):
 R=S.R;parent=P.parent;Z=0*S.C;FZ=[0*q for q in S.LC]
 if L==4:
  # No same-coupling certified seed. Standard cold numerical start at tiny geometry.
  rho=.03;Y=0*S.C;FY=[0*q for q in S.LC];method='cold original ADMM'
 else:
  a=np.load(parent/'lts_hubbard_finite_broad'/f'L6_U{U}_nf18.npz')
  old=orig.local_operators(R.lat,operator_extra(6,'ext12'));assert R.prs[:len(old[3])]==old[3] and R.tri[:len(old[4])]==old[4]
  X=S.positive_big(a['X']);F0=[S.positive(x) for x in S.reduce(pad([a[f'F{i}'] for i in range(4)],R.no))]
  rho=.008;method=f'old same-sector U{U} ext12 dual, padded'
  if U==6 and (P/'L6_U8_state.npz').exists():
   prev=np.load(P/'L6_U8_state.npz');Z=prev['Z'];FZ=[prev[f'FZ{i}'] for i in range(len(S.lgroups))]
   assert all(z.shape==c.shape for z,c in zip(FZ,S.LC));rho=float(prev['rho']);method+=' + same-geometry U8 ext36_ph primal'
  Y=-X/rho;FY=[-x/(rho*S.gam) for x in F0]
 log('initial numerical state',method,'rho',rho)
 return 0,rho,Z,Y,FZ,FY
def advance(s,count,state,L):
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
  if it%25==0 and it<=1300:
   pr,du=rho*math.sqrt(pr),rho*math.sqrt(du);f=1.4 if pr>4*du else 1/1.4 if du>4*pr else 1
   if L==4 and it>700:f=1/1.4 if it%100==0 else 1
   if .0005<=rho*f<=.04:rho,Y,FY=rho*f,Y/f,[y/f for y in FY]
  if it%100==0:log('iteration',it,'approx energy',R.c@x,'rho',rho);guard()
 return it,rho,Z,Y,FZ,FY
def certify(S,state,L,U):
 it,rho,Z,Y,FZ,FY=state;best=-10
 for i,(X,F,mu) in enumerate(S.certificate(-rho*Y,[-rho*S.gam*y for y in FY],stops=(0,3,6,10,15,22,32,48))):
  v=orig.certified_lower(S.R,X,F,mu);log('proposal',it,i,v)
  if v>best:
   best=v;np.savez_compressed(P/f'L{L}_U{U}_{it}.npz',X=X,mu=mu,**{f'F{i}':x for i,x in enumerate(F)},lower=v)
 return best
def main():
 L,U=map(int,sys.argv[1:3]);assert (L,U) in ((4,2),(6,8),(6,6))
 R=orig.Relaxation(L,float(U),L*L,operator_extra(L,'ext36_ph'));phsym.extend(R)
 assert len(R.prs)==len(set(R.prs)) and len(R.tri)==len(set(R.tri))
 guard();log('dimensions',R.mx,R.nz,len(R.f),R.no,'PH rows',len(R.ph))
 S=orig.Solver(R);guard();log('solver built');state=initialize(S,L,U);rows=[]
 if L==6:rows.append((0,certify(S,state,L,U)))
 for count in (500,500,500,500):
  state=advance(S,count,state,L);val=certify(S,state,L,U);rows.append((state[0],val))
  it,rho,Z,Y,FZ,FY=state;np.savez_compressed(P/f'L{L}_U{U}_state.npz',it=it,rho=rho,Z=Z,Y=Y,**{f'FZ{i}':x for i,x in enumerate(FZ)},**{f'FY{i}':x for i,x in enumerate(FY)})
  if time.time()-START>190:break
 best=max(rows,key=lambda r:r[1])
 out=dict(U=U,L=L,nf=L*L//2,rows=rows,best_step=best[0],proposal=best[1],elapsed=time.time()-START,rss_kib=rss(),no=R.no,nz=R.nz,neq=len(R.f))
 (P/f'L{L}_U{U}_screen.json').write_text(json.dumps(out,indent=2));print(json.dumps(out),flush=True)
if __name__=='__main__':main()
