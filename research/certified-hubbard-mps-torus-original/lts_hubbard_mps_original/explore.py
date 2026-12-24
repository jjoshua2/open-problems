"""Original finite-torus optimization extension of attributed raidwaleed MPS generator."""
import os
for e in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[e]='1'
import sys,time,json,resource,gc
from pathlib import Path
from fractions import Fraction as F
import numpy as np
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'lts_hubbard_external_upper349888'))
import run as orig
from audit_mpo import matrices,check_torus,check_small
START=time.time()
# Load pinned extracted baseline function in this namespace; no external I/O.
for key in ('check','QN_LOC','build_sparse_mpo','build_R_mix_f32','build_L_mix_f32','optimize_2site_f32','optimize_1site_f32','fit_mpo_times_mps_f32'):
 globals()[key]=getattr(orig,key)
exec((P/'baseline_source.py').read_text())
def rss():return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
def save_mps(path,mps):
 d={}
 for k,A in enumerate(mps):
  for (qL,s,qR),v in A.items():d[f'{k}_{qL[0]}_{qL[1]}_{s}_{qR[0]}_{qR[1]}']=v
 np.savez(path,**d)
 print('saved',str(path),len(d),'bytes',Path(path).stat().st_size,'elapsed',time.time()-START,'RSS',rss(),flush=True)
def load_mps(path):
 out=[{} for _ in range(64)]
 with np.load(path,allow_pickle=False) as d:
  for key in d.files:
   k,u,v,s,x,y=map(int,key.split('_'));out[k][(u,v),s,(x,y)]=d[key]
 return out
def validate(mps):
 assert len(mps)==64 and all(mps)
 prev={(0,0):1};count=0;orphans=0
 for k,A in enumerate(mps):
  l={};r={}
  for (q,s,t),a in A.items():
   assert s in (0,1,2,3) and t==(q[0]+QN_LOC[s][0],q[1]+QN_LOC[s][1]) and np.all(np.isfinite(a))
   assert 0<=q[0]<=28 and 0<=q[1]<=28 and 0<=t[0]<=28 and 0<=t[1]<=28
   assert a.ndim==2 and min(a.shape)>0
   assert q not in l or l[q]==a.shape[0];l[q]=a.shape[0]
   assert t not in r or r[t]==a.shape[1];r[t]=a.shape[1]
   count+=1
  # Any unused charge labels are allowed, but active shared links must agree.
  assert all(prev[q]==l[q] for q in set(prev)&set(l))
  # Absent charge sectors are exact zero blocks on adjacent site, not incompatible dimensions.
  # Contracting only compatible paths equals zero-padding the missing blocks.
  orphans+=len(set(prev)^set(l))
  prev=r
 assert prev=={(28,28):1}
 if orphans:print('zero-padded orphan charge sectors',orphans,flush=True)
 return count
def canonical(mps):
 b=orig.right_canonicalize_f64([{ky:M.astype(np.float64) for ky,M in A.items()} for A in mps]);print('validated blocks',validate(b),flush=True);n,f=orig.precompute_mps_cert_norms(b,28,28);return b,n,f

def pair(a,b,mpo):
 t=time.time();x=orig.certify_pair_higham(*a,*b,mpo,28,28);print('pair',list(x),'s',time.time()-t,flush=True);return x

def enclosure(Pairs,ids,inflate=16):
 m=len(ids);S=np.zeros((m,m));H=np.zeros((m,m));Sr=np.zeros((m,m));Hr=np.zeros((m,m))
 for i,a in enumerate(ids):
  for j,b in enumerate(ids):
   s,sr,h,hr=Pairs[tuple(sorted((a,b)))];S[i,j]=s;H[i,j]=h;Sr[i,j]=sr;Hr[i,j]=hr
 if m==1:w=[F(1)]
 else:
  L=np.linalg.cholesky(S);Li=np.linalg.inv(L);_,v=np.linalg.eigh(Li@H@Li.T);c=Li.T@v[:,0];c/=np.linalg.norm(c);w=[F(float(x)).limit_denominator(100000) for x in c]
 dm=sum(w[i]*w[j]*F(float(S[i,j])) for i in range(m) for j in range(m))
 de=sum(abs(w[i]*w[j])*F(float(Sr[i,j])) for i in range(m) for j in range(m))*inflate
 nm=sum(w[i]*w[j]*F(float(H[i,j])) for i in range(m) for j in range(m))
 ne=sum(abs(w[i]*w[j])*F(float(Hr[i,j])) for i in range(m) for j in range(m))*inflate
 assert dm>de and nm+ne<0
 hi=(nm+ne)/(64*(dm+de));lo=(nm-ne)/(64*(dm-de))
 return dict(ids=ids,weights=list(map(str,w)),den_lo=str(dm-de),den_hi=str(dm+de),num_hi=str(nm+ne),raw_upper=str(hi),upper_decimal=orig.frac_ceil_dec(hi,8),trial_lower=str(lo),inflate=inflate,central=float(nm/(64*dm)))

def polish(mps,mpo,deadline=720):
 n=len(mps);R=[None]*(n+1);L=[None]*(n+1);R[n]={((28,28),(28,28),0):np.ones((1,1),dtype=np.float32)}
 for k in range(n-1,-1,-1):
  R[k]=build_R_mix_f32(R[k+1],mps[k],mps[k],mpo[k])
  if k%16==0:print('torus right env',k,'elapsed',time.time()-START,'RSS',rss(),flush=True)
 assert rss()<2400*1024
 L[0]={((0,0),(0,0),0):np.ones((1,1),dtype=np.float32)}
 for k in range(n-1):
  e,mps[k],mps[k+1]=optimize_1site_f32(k,L[k],R[k+1],mps[k],mps[k+1],mpo[k],"R",n_lanczos=4)
  L[k+1]=build_L_mix_f32(L[k],mps[k],mps[k],mpo[k]);R[k]=None
  if k%8==0:print('torus forward',k,'local E/site',e/64,'elapsed',time.time()-START,'RSS',rss(),flush=True)
  if time.time()-START>deadline:
   print('bounded partial forward stop',k,flush=True);return mps
 # Save a full forward pass before attempting reverse.
 save_mps(P/'polished_forward_f32.npz',mps)
 if time.time()-START>deadline-60:return mps
 for k in range(n-1,0,-1):
  e,mps[k],mps[k-1]=optimize_1site_f32(k,L[k],R[k+1],mps[k],mps[k-1],mpo[k],"L",n_lanczos=4)
  R[k]=build_R_mix_f32(R[k+1],mps[k],mps[k],mpo[k]);L[k+1]=None
  if k%8==0:print('torus reverse',k,'local E/site',e/64,'elapsed',time.time()-START,'RSS',rss(),flush=True)
  if time.time()-START>deadline:print('bounded partial reverse stop',k,flush=True);return mps
 return mps

def main():
 matrices();check_torus();check_small()
 global START
 if '--resume' in sys.argv:
  START=time.time()-249.2
  mps=load_mps(P/'base_f32.npz');phi=load_mps(P/'wrap_f32.npz');bonds=check_torus();mpo=orig.build_sparse_mpo(64,bonds,8.)
  print('resume saved baseline; cumulative CPU opportunity elapsed',time.time()-START,flush=True)
 else:
  mps,phi,mpo,bonds=train_baseline()
  save_mps(P/'base_f32.npz',mps);save_mps(P/'wrap_f32.npz',phi)
 b0=canonical(mps);b1=canonical(phi);del phi
 pairs={}
 for i,j in [(0,0),(0,1),(1,1)]:pairs[i,j]=pair([b0,b1][i],[b0,b1][j],mpo)
 baseline=enclosure(pairs,[0,1]);print('baseline certified',json.dumps(baseline),flush=True)
 (P/'baseline.json').write_text(json.dumps(dict(baseline=baseline,pairs={str(k):v for k,v in pairs.items()}),indent=2))
 # Avoid retaining exact basis copies while generating new trial.
 del b0,b1;gc.collect()
 mps=polish(mps,mpo)
 save_mps(P/'polished_f32.npz',mps);b2=canonical(mps);del mps;gc.collect()
 pairs[2,2]=pair(b2,b2,mpo);diag=enclosure(pairs,[2]);print('polished diagonal certified',json.dumps(diag),flush=True)
 # Reconstitute baseline states from saved exact f32 entries, same canonicalization used above.
 b0=canonical(load_mps(P/'base_f32.npz'));pairs[0,2]=pair(b0,b2,mpo);del b0;gc.collect()
 b1=canonical(load_mps(P/'wrap_f32.npz'));pairs[1,2]=pair(b1,b2,mpo);del b1,b2;gc.collect()
 candidates=[enclosure(pairs,ids) for ids in ([0,1],[2],[0,2],[1,2],[0,1,2])]
 best=min(candidates,key=lambda d:F(d['raw_upper']))
 out=dict(baseline=baseline,polished=diag,candidates=candidates,best=best,pairs={str(k):v for k,v in pairs.items()},elapsed=time.time()-START,rss_kib=rss())
 (P/'result.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':main()
