"""Certified four-particle discrete occupancy bound after electrostatic completion.
No truncation of electron position space: low-Q cells/outside support merged
into a dummy with pair potential zero. All integer pair minima are exhaustive."""
import numpy as np, math, json, subprocess,sys
from poly_tight import polys,bern_range
from ival import PI,expneg
from fractions import Fraction as F
from itertools import product
from ival import I,pos
import os
if os.environ.get("ALT_NORM")=="1":
 from poly_tight_alt import evaluate_boxes,const,h,get,root
else:
 from poly_tight import evaluate_boxes,const,h,get,root
def run(rx,ry,a,cs,kind,refine=4,threshold_gap=.035,L=F(1)):
 L=F(L);assert L>0 and (L*4).denominator==1
 rx,ry,a=map(F,[rx,ry,a]);cs=list(map(F,cs));cen=[(sx*rx/2,sy*ry/2,F(0)) for sx,sy in product([-1,1],repeat=2)]
 centers=[I(np.array([get(c[k]).l for c in cen])[None,:],np.array([get(c[k]).h for c in cen])[None,:]) for k in range(3)]
 ext=[math.ceil(4*(rx/2+2*a)),math.ceil(4*(ry/2+2*a)),math.ceil(4*2*a)]
 roots=np.array(list(product(*(range(n) for n in ext))),float)/4
 lo=roots.copy();hi=lo+.25;labels=np.arange(len(lo));bounds=np.zeros(len(roots));offs=np.array(list(product([0,.5],repeat=3)))
 nbox=0
 for level in range(refine+1):
  q=np.concatenate([evaluate_boxes(lo[k:k+4000],hi[k:k+4000],centers,a,cs,kind) for k in range(0,len(lo),4000)]);nbox+=len(lo)
  n=min(48,len(lo));idx=np.argpartition(q,-n)[-n:];mid=(lo[idx]+hi[idx])/2
  threshold=float(np.max(evaluate_boxes(mid,mid,centers,a,cs,kind)))-threshold_gap
  # Only computational selection; all removed boxes retained by root maximum.
  keep=(q>threshold) if level<refine else np.zeros(len(q),bool)
  np.maximum.at(bounds,labels[~keep],q[~keep])
  if not np.any(keep):break
  step=hi[keep]-lo[keep];lo=(lo[keep,None,:]+step[:,None,:]*offs).reshape(-1,3);hi=lo+np.repeat(step/2,8,axis=0);labels=np.repeat(labels[keep],8)
 qmax=float(np.max(bounds));mask=bounds>qmax-threshold_gap
 # Keep separate inside/outside low-Q dummies so a discarded inner cube
 # cannot evade its rigorous fermion kinetic occupancy penalty.
 in_root=np.all(roots+.25<=float(L),axis=1)
 lo_in=float(np.max(bounds[(~mask)&in_root])) if np.any((~mask)&in_root) else 0.
 lo_out=float(np.max(bounds[(~mask)&(~in_root)])) if np.any((~mask)&(~in_root)) else 0.
 lows=[];highs=[];qs=[];inside0=[]
 for signs in product([-1,1],repeat=3):
  signs=np.array(signs);a0=roots[mask]*signs;a1=(roots[mask]+.25)*signs
  lows.extend(np.minimum(a0,a1));highs.extend(np.maximum(a0,a1));qs.extend(bounds[mask]);inside0.extend(in_root[mask].astype(np.int64))
 for d,q in [(1,lo_in),(0,lo_out)]:
  lows.append([0,0,0]);highs.append([0,0,0]);qs.append(max(q,0));inside0.append(d)
 lows=np.array(lows);highs=np.array(highs);qs=np.array(qs);idx=np.argsort(-qs,kind='stable');di=np.where(idx>=len(idx)-2)[0]
 lows=lows[idx];highs=highs[idx];qs=qs[idx];inside=np.array(inside0,np.int64)[idx];n=len(qs)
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
 # Neumann bracketing on symmetric box B=[-L,L]^3. The ground
 # state transform has weight f²=exp(-2 sum g). First weighted kinetic
 # eigenvalue is zero; second >= (min weight/max weight)*pi²/(8 L²).
 # All coefficients are rational, evaluate g via its Bernstein primitive.
 Cw,_=polys(tuple(cs),kind);npoly=len(Cw)
 primitive=[F(0)]
 for c in Cw:primitive.append(primitive[-1]+c/npoly)
 g_lo=math.inf;g_hi=-math.inf
 cells=np.array(list(product(range(int(L*8)),repeat=3)),float)/8
 for k in range(0,len(cells),4000):
  b0=cells[k:k+4000];b1=b0+1/8
  xyz=[I(b0[:,j,None],b1[:,j,None])-centers[j] for j in range(3)]
  ss=root(sum((x.sq() for x in xyz),I(0)))/(2*get(a))
  G=(2*get(a)*bern_range(tuple(primitive),ss)).sum(1)
  g_lo=min(g_lo,float(G.l.min()));g_hi=max(g_hi,float(G.h.max()))
 gap=(expneg(2*(I(g_hi)-I(g_lo)))*PI.sq()/(8*get(L).sq())).l
 gap_micro=max(0,int(math.floor(float(gap)*1e6-1e-6)))
 assert np.sum(inside[di])==1
 # exact integers sorted by decreasing Q. Exhaustive 4-multisets with
 # pruning bounds using nonnegative pair weights, all combinatorial.
 inp=str(n)+'\n'+' '.join(map(str,Q))+'\n'+'\n'.join(' '.join(map(str,w)) for w in W)+'\n'
 inp+=' '.join(map(str,inside))+'\n'+str(gap_micro)+'\n'
 z=subprocess.run(['./discrete_pauli'],input=inp,text=True,capture_output=True,check=True)
 best,*witness=map(int,z.stdout.split())
 base=int(subprocess.run(["./discrete_min"],input=inp,text=True,capture_output=True,check=True).stdout.split()[0]);assert best>=base
 # Independent exact minimizer: fix first unordered pair (i,j) and
 # vectorize all remaining two indices including their mutual interaction.
 # All values int64, far within representable range; this checks C++ result.
 check=best
 for i in range(n):
  if -4*Q[i]>=check:break
  for j in range(i,n):
   ej=-Q[i]-Q[j]+W[i,j]
   u=-Q[j:]+W[i,j:]+W[j,j:]
   if ej+2*int(u.min())>=check:continue
   z=ej+u[:,None]+u[None,:]+W[j:,j:]+gap_micro*np.maximum(0,inside[i]+inside[j]+inside[j:,None]+inside[None,j:]-2)
   check=min(check,int(z.min()))
 assert check==best,(check,best)
 C=const(rx,ry,a,kind);floor=(C+get(F(best,4*10**6))).l;rounded=F(math.floor(float(floor)*1e6-1e-6),10**6)
 row=dict(rx=str(rx),ry=str(ry),a=str(a),coefficients=list(map(str,cs)),kind=kind,refine=refine,threshold_gap=threshold_gap,boxes=nbox,retained=n,dummy_index=di.tolist(),Qmax=qmax,discrete_per_atom=best/4e6,unretained_floor=float(C.l-qmax),lower=float(rounded),lower_rational=str(rounded),integer_min=best,without_pauli_min=base,pauli_gain=(best-base)/4e6,independent_integer_min=check,witness=witness,local_box=str(L),gap_micro=gap_micro,weight_exponent_range=[g_lo,g_hi],inside=int(inside.sum()),alt_norm=os.environ.get('ALT_NORM','0'))
 print(row,flush=True);return row
if __name__=='__main__':
 rx,ry=sys.argv[1:3];a,kind=sys.argv[3:5]
 cs=json.load(open(f'poly_{rx}_{ry}_{a.replace("/","-")}_{kind}.json'))['coefficients']
 gap=float(sys.argv[5]) if len(sys.argv)>5 else .035;refine=int(sys.argv[6]) if len(sys.argv)>6 else 4
 L=F(sys.argv[7]) if len(sys.argv)>7 else F(1)
 out=run(rx,ry,a,cs,kind,refine,gap,L);json.dump(out,open(f'pair_pauli_split_{rx}_{ry}_{a.replace(chr(47),chr(45))}_{gap}_{refine}_'+os.environ.get('ALT_NORM','0')+'_'+str(L).replace('/','-')+'.json','w'),indent=2)
