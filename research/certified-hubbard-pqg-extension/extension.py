"""Original extra nearest-neighbor triple operators layered on detochenko #346726.
Original public source: pinned head 233385b42ab8b2674d3e3724f8315071903efe11,
Apache 2.0; see ../lts_hubbard_comp346726/README.md, LICENSE and NOTICE.
This screen is NOT itself a rigorous certificate; witness checked separately.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sys,time,resource,json,math,itertools
from pathlib import Path
root=Path(__file__).resolve().parent.parent
source=next((root/name for name in ('certified-hubbard-external-346726','lts_hubbard_comp346726') if (root/name/'run.py').is_file()),None)
assert source is not None, 'Missing pinned attributed sibling source'
import hashlib
assert hashlib.sha1(b'blob '+str((source/'run.py').stat().st_size).encode()+b'\0'+(source/'run.py').read_bytes()).hexdigest()=='ca1b7e106f633520c9e577363dd4fabe32c18a07'
sys.path.insert(0,str(source))
import run as orig
import numpy as np
L,U,N=8,8.,56
far=[(x,y) for x in range(-2,3) for y in range(-2,3) if 2<=x*x+y*y<=5]
base_extra=[p for d in far for p in ((d,d),((0,0),d),(d,(0,0)))]
nb=[(1,0),(-1,0),(0,1),(0,-1)]
added=[(a,b) for a,b in itertools.permutations(nb,2)]
assert len(added)==12 and not set(added)&set(base_extra)
extra=base_extra+added

def rss():return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss

def log(x):orig.log(f'{x}; RSS={rss()/1024:.1f} MiB')

def assert_budget():
 if rss()>1500*1024:raise RuntimeError('screen exceeded 1.5 GiB process memory budget')

def advance(s,count,state=None):
 """Same published ADMM iteration, with resumable state and bounded segment."""
 R,lat,m,mx=s.R,s.R.lat,s.R.lat.m,s.R.mx
 if state is None:
  k0=0;rho=.03;Z,Y,FZ,FY=0*s.C,0*s.C,[0*q for q in s.LC],[0*q for q in s.LC]
 else:k0,rho,Z,Y,FZ,FY=state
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
   if it>700:f=1/1.4 if it%100==0 else 1
   rho,Y,FY=rho*f,Y/f,[y/f for y in FY]
  if it%100==0:log(f'iteration {it}: approximate energy {R.c@x:.9f}');assert_budget()
 return it,rho,Z,Y,FZ,FY

def save_state(state):
 it,rho,Z,Y,FZ,FY=state
 np.savez_compressed('solver_state.npz',it=it,rho=rho,Z=Z,Y=Y,**{f'FZ{i}':x for i,x in enumerate(FZ)},**{f'FY{i}':x for i,x in enumerate(FY)})
def load_state(s):
 f=np.load('solver_state.npz');return int(f['it']),float(f['rho']),f['Z'],f['Y'],[f[f'FZ{i}'] for i in range(len(s.LC))],[f[f'FY{i}'] for i in range(len(s.LC))]

def certify(s,state):
 it,rho,Z,Y,FZ,FY=state;best=-10
 for X,F,mu in s.certificate(-rho*Y,[-rho*s.gam*y for y in FY]):
  val=orig.certified_lower(s.R,X,F,mu,log);log(f'proposed cert {val:.10f}')
  if val>best:
   best=val;np.savez_compressed(f'dual_ext_{it}.npz',X=X,mu=mu,**{f'F{i}':x for i,x in enumerate(F)},lower=val)
 return best

def main():
 count=int(sys.argv[1]) if len(sys.argv)>1 else 300
 log(f'added ordered pairs {added}')
 t=time.time();R=orig.Relaxation(L,U,N,extra);assert_budget();log(f'build complete {R.mx}+{R.nz} variables; eq {len(R.f)} blocks {R.no}; seconds {time.time()-t:.2f}')
 S=orig.Solver(R);assert_budget();log(f'solver built seconds {time.time()-t:.2f}')
 state=load_state(S) if '--resume' in sys.argv else None
 if count==0:return
 state=advance(S,count,state);save_state(state);val=certify(S,state)
 print(json.dumps({'iterations':state[0],'proposal_lower':val,'seconds':time.time()-t,'rss_kib':rss(),'no':R.no,'nz':R.nz,'neq':len(R.f)}),flush=True)
if __name__=='__main__':main()
