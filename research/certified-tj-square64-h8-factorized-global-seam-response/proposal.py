import os,sys,json,time
from fractions import Fraction as F
from itertools import product,combinations
import numpy as np
from pathlib import Path
root=Path(os.environ.get("TJ_TILE_DIR","qmbl_tj_singlet_4x4")).resolve()
os.chdir(root);sys.path.insert(0,str(root))
from cheb import cheb,make_exact,energy,words,fi
r=json.load(open('cheb72_witness.json'))[0]
q,scale=make_exact(cheb(r['parity'],r['steps']),r['coefficients'])
Et,Z,num=energy(q)
assert scale==r['scale'] and Z==int(r['norm']) and num==int(r['num']) and Et==F(r['E']) and np.array_equal(q,-q[fi])
print('seed',str(Et),Z,int(np.max(np.abs(q))),flush=True)
s=words.astype(np.uint64)
pos=[(x,y)for x in range(4)for y in range(4)];E=[(i,j)for i,j in combinations(range(16),2)if sum(abs(a-b)for a,b in zip(pos[i],pos[j]))==1]
sites=[i for i,(x,y)in enumerate(pos)if x in (0,3)or y in (0,3)]
assert len(E)==24 and len(sites)==12
def parity(a):
 x=a.copy()
 for k in (16,8,4,2,1):x^=x>>k
 return 1-2*(x&1).astype(np.int64)
def gram(A,B):
 assert len(A)==len(B) and len(A)<2**24
 # 18-bit signed limbs: row count <2^24 gives magnitude<2^60 for each inner sum.
 k=18;mask=(1<<k)-1
 def split(a):
  z=[]
  while int(a.min())<-mask or int(a.max())>mask:z.append(a&mask);a=a>>k
  z.append(a);return z
 a=split(A);b=split(B);out=np.zeros((A.shape[1],B.shape[1]),dtype=object)
 for i,x in enumerate(a):
  for j,y in enumerate(b):
   out+=(x.T@y).astype(object)*(1<<(k*(i+j)))
 return out
def local(d):
 targets=[];values=[]
 for i in sites:
  occ=(s>>(2*i))&3
  sel=(occ==0)if d==1 else (occ==1)
  t=s[sel];p=2*i;v=q[sel]*parity(t&np.uint64((1<<p)-1))
  targets.append(t^np.uint64(1<<p));values.append(v)
 u=np.unique(np.concatenate(targets));V=np.zeros((len(u),len(sites)),dtype=np.int64)
 for j,(t,v) in enumerate(zip(targets,values)):
  loc=np.searchsorted(u,t);assert np.all(u[loc]==t) and len(np.unique(loc))==len(loc);V[loc,j]=v
 assert np.all(((u&(u>>1))&np.uint64(0x55555555))==0)
 assert np.all(np.bitwise_count(u&np.uint64(0x55555555))==7+d) and np.all(np.bitwise_count(u&np.uint64(0xaaaaaaaa))==7)
 # Integer 10 H, apply only into union bra support, each per directed term is injective.
 HV=np.zeros_like(V)
 def update(t,idx,w):
  ii=np.searchsorted(u,t);sel=ii<len(u);ii=ii[sel];idx=idx[sel]
  ok=u[ii]==t[sel];ii=ii[ok];idx=idx[ok]
  if isinstance(w,np.ndarray):w=w[sel][ok,None]
  HV[ii]+=w*V[idx]
 for i,j in E:
  a=(u>>(2*i))&3;b=(u>>(2*j))&3
  idx=np.flatnonzero(((a==1)&(b==2))|((a==2)&(b==1)))
  HV[idx]-=2*V[idx]
  update(u[idx]^np.uint64((3<<(2*i))|(3<<(2*j))),idx,2)
  for dst,src in [(i,j),(j,i)]:
   for sp in (0,1):
    m=(((u>>(2*dst))&3)==0)&(((u>>(2*src+sp))&1)==1)
    idx=np.flatnonzero(m);v=u[idx];p,k=sorted((2*dst+sp,2*src+sp));mask=(1<<k)-(1<<(p+1))
    update(v^np.uint64((1<<(2*dst+sp))|(1<<(2*src+sp))),idx,-10*parity(v&np.uint64(mask)))
 assert int(np.max(np.abs(V)))*240<2**63 and int(np.max(np.abs(HV)))<=int(np.max(np.abs(V)))*240
 G=gram(V,V);H=gram(V,HV);assert np.array_equal(G,G.T) and np.array_equal(H,H.T)
 # Diagonal Gram equals exact single creation/annih norm.
 for j,i in enumerate(sites):
  occ=(s>>(2*i))&3;sel=occ==0 if d==1 else occ==1
  assert G[j,j]==sum(int(x)**2 for x in q[sel])
 print('charge',d,len(u),'Gdiag',[str(G[j,j])for j in range(len(sites))],flush=True)
 return dict(d=d,sites=sites,dim=len(u),G=[[str(x)for x in row]for row in G],H=[[str(x)for x in row]for row in H])
M=[local(1),local(-1)]
# Actual four 4x4 tiles with all 128 physical bonds; group pairs across seam.
at={}
for a,(ox,oy) in enumerate(product(range(0,8,4),repeat=2)):
 for i,(x,y) in enumerate(pos):at[ox+x,oy+y]=(a,i)
edges=[];pairs={}
for x,y in product(range(8),repeat=2):
 a,i=at[x,y]
 for xx,yy in [((x+1)%8,y),(x,(y+1)%8)]:
  b,j=at[xx,yy]
  if a==b:edges.append((a,tuple(sorted((i,j)))));continue
  if a>b:p=(b,a);edge=(j,i)
  else:p=(a,b);edge=(i,j)
  pairs.setdefault(p,[]).append(edge)
assert len(edges)==96 and len(pairs)==4 and all(len(v)==8 for v in pairs.values())
assert set(edges)=={(a,e)for a in range(4)for e in E}
G=[np.array(m['G'],object)for m in M];H=[np.array(m['H'],object)for m in M]
G=[np.vectorize(int,otypes=[object])(x)for x in G];H=[np.vectorize(int,otypes=[object])(x)for x in H]
si={v:i for i,v in enumerate(sites)}
g0=0;h0=0;pairout=[]
for p,ee in pairs.items():
 for d in (0,1):
  a,b=d,1-d
  g=sum(G[a][si[i],si[k]]*G[b][si[j],si[l]]for i,j in ee for k,l in ee)
  h=sum(H[a][si[i],si[k]]*G[b][si[j],si[l]]+G[a][si[i],si[k]]*H[b][si[j],si[l]]for i,j in ee for k,l in ee)
  assert g>0
  # spin-reversal partner same amplitudes up to global signs from graded unitary; norms/energy same.
  g0+=2*g;h0+=2*h
  pairout.append(dict(pair=p,d=d,G=str(g),H=str(h),edges=ee))
normK=F(g0,Z*Z);internal=F(h0,10*Z*Z)+2*Et*normK
# Full seed energy including all −J/4 outer seams, zero local spin.
sq=[int(x)**2 for x in q]
ns=[F(sum(v for v,o in zip(sq,(s>>(2*i))&3)if o),Z)for i in range(16)]
assert sum(ns)==14
seed=4*Et-F(1,10)*sum(ns[i]*ns[j]for ee in pairs.values()for i,j in ee)
prior=next(x for x in json.load(open('certified.json'))if x['id']=='tJ/square_64_P_h8_J0.4')
assert seed==F(prior['raw_upper'])
# H01=norm(Kψ); H11 ≤ internal, since seam hopping changes tile charge and graph bipartite rules out one-hop connection within excitation space; all seam exchange ≤0.
# Normalize reference and write upper quadratic (seed normalized).
print('seed',float(seed),'normK',float(normK),'H11 internal',float(internal),'Eexc',float(internal/normK),flush=True)
A=np.array([[float(seed),float(normK)**.5],[float(normK)**.5,float(internal/normK)]])
ev,v=np.linalg.eigh(A);b=round(v[1,0]/v[0,0]/float(normK)**.5*10**8)
coef=F(b,10**8);U=(seed+2*coef*normK+coef*coef*internal)/(1+coef*coef*normK)
print('candidate',float(U),'gain',float(seed-U),'coef',coef,flush=True)
oldU=U;oldcoef=coef
# Negative singlet seam exchange: retain exact product on untouched-untouched seams,
# use affected-vs-untouched occupied-shell lower via fixed charge and min seed density,
# drop only the directly affected-affected seam term, negative semidefinite.
retained=F(0);nsmin=min(ns)
for z in pairout:
 p=tuple(z['pair']);d=z['d'];a,b=p
 Affected={a:1 if d==0 else 3,b:3 if d==0 else 1}
 gain=F(0)
 for w,ee in pairs.items():
  if w==p:continue
  if not any(x in Affected for x in w):
   gain+=F(1,10)*sum(ns[i]*ns[j]for i,j in ee)
  else:
   hit=[x for x in w if x in Affected];assert len(hit)==1
   x=hit[0];ix=0 if w[0]==x else 1
   assert len({e[ix]for e in ee})==8
   gain+=F(1,10)*(8-Affected[x])*nsmin
 retained+=2*F(int(z['G']),Z*Z)*gain
newinternal=internal-retained
A=np.array([[float(seed),float(normK)**.5],[float(normK)**.5,float(newinternal/normK)]])
ev,v=np.linalg.eigh(A);b=round(v[1,0]/v[0,0]/float(normK)**.5*10**8)
coef=F(b,10**8);U=(seed+2*coef*normK+coef*coef*newinternal)/(1+coef*coef*normK)
assert U<oldU<seed
print('retained',float(retained/normK),'candidate',float(U),'gain',float(seed-U),'coef',coef,flush=True)
out=dict(retained=str(retained),newinternal=str(newinternal),oldU=str(oldU),oldcoef=str(oldcoef),prior=str(seed),normK=str(normK),internal=str(internal),coef=str(coef),U=str(U),pairout=pairout,tileE=str(Et),tileZ=str(Z),matrices=M)
print('RESULT '+json.dumps(out,separators=(',',':')),flush=True)
