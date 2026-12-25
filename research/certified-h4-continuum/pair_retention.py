"""Certified four-particle discrete occupancy bound after electrostatic completion.
No truncation of electron position space: low-Q cells/outside support merged
into a dummy with pair potential zero. All integer pair minima are exhaustive."""
import numpy as np, math, json, subprocess,sys
from fractions import Fraction as F
from itertools import product
from ival import I,pos
from rectangular import evaluate_boxes,const,h,get,root
def run(rx,ry,a,beta,kind,refine=4,threshold_gap=.035):
 rx,ry,a,beta=map(F,[rx,ry,a,beta]);cen=[(sx*rx/2,sy*ry/2,F(0)) for sx,sy in product([-1,1],repeat=2)]
 centers=[I(np.array([get(c[k]).l for c in cen])[None,:],np.array([get(c[k]).h for c in cen])[None,:]) for k in range(3)]
 ext=[math.ceil(4*(rx/2+2*a)),math.ceil(4*(ry/2+2*a)),math.ceil(4*2*a)]
 roots=np.array(list(product(*(range(n) for n in ext))),float)/4
 lo=roots.copy();hi=lo+.25;labels=np.arange(len(lo));bounds=np.zeros(len(roots));offs=np.array(list(product([0,.5],repeat=3)))
 nbox=0
 for level in range(refine+1):
  q=np.concatenate([evaluate_boxes(lo[k:k+4000],hi[k:k+4000],centers,a,beta,kind) for k in range(0,len(lo),4000)]);nbox+=len(lo)
  n=min(48,len(lo));idx=np.argpartition(q,-n)[-n:];mid=(lo[idx]+hi[idx])/2
  threshold=float(np.max(evaluate_boxes(mid,mid,centers,a,beta,kind)))-threshold_gap
  # Only computational selection; all removed boxes retained by root maximum.
  keep=(q>threshold) if level<refine else np.zeros(len(q),bool)
  np.maximum.at(bounds,labels[~keep],q[~keep])
  if not np.any(keep):break
  step=hi[keep]-lo[keep];lo=(lo[keep,None,:]+step[:,None,:]*offs).reshape(-1,3);hi=lo+np.repeat(step/2,8,axis=0);labels=np.repeat(labels[keep],8)
 qmax=float(np.max(bounds));mask=bounds>qmax-threshold_gap
 dummy=float(np.max(bounds[~mask])) if np.any(~mask) else 0.;dummy=max(dummy,0)
 # Dummy represents union of all omitted roots and exterior. It has zero pair lower bound.
 lows=[];highs=[];qs=[]
 for signs in product([-1,1],repeat=3):
  signs=np.array(signs);a0=roots[mask]*signs;a1=(roots[mask]+.25)*signs
  lows.extend(np.minimum(a0,a1));highs.extend(np.maximum(a0,a1));qs.extend(bounds[mask])
 lows.append([0,0,0]);highs.append([0,0,0]);qs.append(dummy)
 lows=np.array(lows);highs=np.array(highs);qs=np.array(qs);idx=np.argsort(-qs,kind='stable');di=np.where(idx==len(idx)-1)[0].item()
 lows=lows[idx];highs=highs[idx];qs=qs[idx];n=len(qs)
 if n>3500:raise RuntimeError(f'bounded enumeration too large: {n}')
 W=np.zeros((n,n),np.int64);Q=np.ceil(qs*1e6+1e-6).astype(np.int64)
 for i in range(0,n,100):
  l=lows[i:i+100,None,:];u=highs[i:i+100,None,:]
  dmax=np.maximum(abs(l-highs[None,:,:]),abs(u-lows[None,:,:]))
  d=root(I(dmax).sq().sum(2));zero=d.l<=0;safe=I(np.where(zero,1,d.l),np.where(zero,1,d.h))
  p=(h(safe/get(a),kind)/safe).l
  p=np.maximum(0,np.floor(p*1e6-1e-6)).astype(np.int64)
  W[i:i+len(p)]=p
 W[di,:]=0;W[:,di]=0;assert np.array_equal(W,W.T)
 # exact integers sorted by decreasing Q. Exhaustive 4-multisets with
 # pruning bounds using nonnegative pair weights, all combinatorial.
 inp=str(n)+'\n'+' '.join(map(str,Q))+'\n'+'\n'.join(' '.join(map(str,w)) for w in W)+'\n'
 z=subprocess.run(['./discrete_min'],input=inp,text=True,capture_output=True,check=True)
 best,*witness=map(int,z.stdout.split())
 C=const(rx,ry,a,kind);floor=(C+get(F(best,4*10**6))).l;rounded=F(math.floor(float(floor)*1e6-1e-6),10**6)
 row=dict(rx=str(rx),ry=str(ry),a=str(a),beta=str(beta),kind=kind,refine=refine,threshold_gap=threshold_gap,boxes=nbox,retained=n,dummy_index=di,Qmax=qmax,discrete_per_atom=best/4e6,unretained_floor=float(C.l-qmax),lower=float(rounded),lower_rational=str(rounded),integer_min=best,witness=witness)
 print(row,flush=True);return row
if __name__=='__main__':
 rx,ry=sys.argv[1:3];a,beta,kind=sys.argv[3:6]
 out=run(rx,ry,a,beta,kind);json.dump(out,open(f'pair_{rx}_{ry}_{a.replace("/","-")}.json','w'),indent=2)
