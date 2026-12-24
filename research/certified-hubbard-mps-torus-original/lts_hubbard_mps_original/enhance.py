"""Second original variational arm: full torus two-site χ1280 update of saved polished trial."""
import time,json,gc
from fractions import Fraction as F
import numpy as np
import explore as e
p=e.P
T=time.time()
def elapsed():return time.time()-T
def optimize(mps,mpo,chi=1280,limit=320):
 n=len(mps);R=[None]*(n+1);L=[None]*(n+1);R[n]={((28,28),(28,28),0):np.ones((1,1),dtype=np.float32)}
 for k in range(n-1,-1,-1):R[k]=e.build_R_mix_f32(R[k+1],mps[k],mps[k],mpo[k])
 L[0]={((0,0),(0,0),0):np.ones((1,1),dtype=np.float32)}
 for k in range(n-1):
  en,mps[k],mps[k+1]=e.optimize_2site_f32(k,L[k],R[k+2],mps[k],mps[k+1],mpo[k],mpo[k+1],chi,"R",n_lanczos=4)
  L[k+1]=e.build_L_mix_f32(L[k],mps[k],mps[k],mpo[k]);R[k]=None
  if k%8==0:print('two-site forward',k,'local E/site',en/64,'elapsed',elapsed(),'RSS',e.rss(),flush=True)
  if elapsed()>limit or e.rss()>2400*1024:print('bounded forward stop',k,flush=True);return mps
 e.save_mps(p/'torus1280_forward_f32.npz',mps)
 if elapsed()>limit-40:return mps
 for k in range(n-2,-1,-1):
  en,mps[k],mps[k+1]=e.optimize_2site_f32(k,L[k],R[k+2],mps[k],mps[k+1],mpo[k],mpo[k+1],chi,"L",n_lanczos=4)
  R[k+1]=e.build_R_mix_f32(R[k+2],mps[k+1],mps[k+1],mpo[k+1]);L[k+1]=None
  if k%8==0:print('two-site reverse',k,'local E/site',en/64,'elapsed',elapsed(),'RSS',e.rss(),flush=True)
  if elapsed()>limit or e.rss()>2400*1024:print('bounded reverse stop',k,flush=True);return mps
 return mps
def main():
 bonds=e.check_torus();mpo=e.orig.build_sparse_mpo(64,bonds,8.)
 mps=optimize(e.load_mps(p/'polished_f32.npz'),mpo)
 e.save_mps(p/'torus1280_f32.npz',mps)
 b3=e.canonical(mps);del mps;gc.collect()
 pairs={(3,3):e.pair(b3,b3,mpo)}
 diag=e.enclosure(pairs,[3]);print('two-site diagonal certified',json.dumps(diag),flush=True)
 old=json.loads((p/'result.json').read_text())
 print('old upper',old['best']['upper_decimal'],flush=True)
 # New and previous wrap partner are enough to test the cheap additional subspace.
 pairs[1,1]=old['pairs']['(1, 1)'];b1=e.canonical(e.load_mps(p/'wrap_f32.npz'));pairs[1,3]=e.pair(b1,b3,mpo);del b1;gc.collect()
 cand=[diag,e.enclosure(pairs,[1,3])]
 # Include previously optimized 3-vector only if affordable; all pair entries exact re-use from saved checkpoints.
 if elapsed()<370:
  for i in (0,2):
   b=e.canonical(e.load_mps(p/('base_f32.npz' if i==0 else 'polished_f32.npz')))
   pairs[i,3]=e.pair(b,b3,mpo);del b;gc.collect()
  import ast
  for k,v in old['pairs'].items():pairs[ast.literal_eval(k)]=v
  cand.append(e.enclosure(pairs,[0,1,2,3]));cand.append(e.enclosure(pairs,[1,2,3]))
 best=min([old['best']]+cand,key=lambda x:F(x['raw_upper']))
 out=dict(old_best=old['best'],candidates=cand,best=best,pairs={str(k):v for k,v in pairs.items()},elapsed=elapsed(),cumulative_approx_elapsed=375.4+elapsed(),rss_kib=e.rss())
 (p/'enhance_result.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':main()
