from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import json,sys,time
start=time.monotonic()
def log(*x):print(*x,'elapsed',time.monotonic()-start,flush=True)
Z=(0,0)
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1])
def conj(a):return(a[0]+a[1],-a[1])
def sc(a,x):return(a[0]*x,a[1]*x)
def norm(a):return a[0]*a[0]+a[0]*a[1]+a[1]*a[1]
def real(a):return F(a[0])+F(a[1],2) if isinstance(a[1],int) else F(a[0])+F(a[1])/2
def sumi(xs):
 a=Z
 for b in xs:a=add(a,b)
 return a
def qclass(x,y):return min((x%6,y%6),((x+3)%6,(y+3)%6))
def orbit(p):
 x,y=p
 return {qclass(a*s,b*t) for a,b in [(x,y),(y,x)] for s in [-1,1] for t in [-1,1]}
P=Path('../p36_u4_af_residual')
def put(map_,ij,val):
 if val!=Z:map_[ij]=add(map_.get(ij,Z),val)
def left(A,C):
 out={}
 for (i,j),x in C.items():
  for k,a in A[i].items():put(out,(k,j),mul(a,x))
 return out
def right(B,C):
 out={}
 for (i,j),x in C.items():
  for k,b in B[j].items():put(out,(i,k),mul(x,b))
 return out
def dot(A,B):
 if len(A)>len(B):return conj(dot(B,A))
 s=Z
 for k,a in A.items():
  b=B.get(k,Z)
  if b!=Z:s=add(s,mul(conj(a),b))
 return s
def metricC(C,G,side):
 return {ij:sc(v,G[ij[1] if side=='right' else ij[0]]) for ij,v in C.items()}
def compute():
 M=int((P/'scale.txt').read_text())
 old=json.loads((P/'moments.json').read_text())
 assert M==int(old['M']);V=int(old['V']);W=F(old['W']);mu=F(old['mu'])
 states=[];G=[];moms=[]
 for line in (P/'metric.tsv').read_text().splitlines():
  k,i,a,x,y,g=map(int,line.split());assert k==len(states) and g>0
  states.append((i,a));moms.append((x,y));G.append(g)
 assert len(G)==325 and G[0]==1 and states[0]==(-1,-1)
 assert Counter(moms[1:])=={qclass(x,y):18 for x in range(6) for y in range(6)}
 reps=sorted({min(orbit(qclass(x,y))) for x in range(6) for y in range(6)})
 assert reps==[(0,0),(0,1),(0,2),(0,3),(1,1),(1,2)]
 assert [len(orbit(p)) for p in reps]==[1,4,4,1,4,4]
 gmap={p:i+2 for i,r in enumerate(reps) for p in orbit(r)};assert len(gmap)==18
 C=[{} for _ in range(8)];C[0][0,0]=(M,0)
 seen=set();allrows=[];counts=[1]+[0]*7
 for line in (P/'residual.tsv').read_text().splitlines():
  i,j,a,b=map(int,line.split());assert (i,j) not in seen and i>=0 and j>=0 and i<325 and j<325 and (i or j)
  seen.add((i,j));assert qclass(moms[i][0]+moms[j][0],moms[i][1]+moms[j][1])==(0,0)
  g=1 if i==0 or j==0 else gmap[moms[i]]
  counts[g]+=1
  if (a,b)!=Z:C[g][i,j]=(a,b)
  allrows.append((g,i,j,a,b))
 assert len(seen)==5868 and sum(counts)==5869 and counts[1]==36
 assert counts[2:]==[len(orbit(r))*18*18 for r in reps]
 Path('groups.tsv').write_text(f'0\t0\t0\t{M}\t0\n'+'\n'.join('\t'.join(map(str,row)) for row in allrows)+'\n')
 n=[sum(G[i]*G[j]*norm(v) for (i,j),v in c.items()) for c in C]
 assert n[0]==M*M and sum(n[1:])==V
 B={}
 for line in (P/'matrices.tsv').read_text().splitlines():
  name,i,j,a,b=line.split();i,j,a,b=map(int,(i,j,a,b))
  mat=B.setdefault(name,[{} for _ in range(325)])
  assert i not in mat[j];mat[j][i]=(a,b)
 assert set(B)=={'K_up','K_dn','A_1_0_0','A_-1_0_0','A_1_1_0','A_-1_1_0'}
 for A in B.values():
  for j,col in enumerate(A):
   for i,x in col.items():assert A[i].get(j,Z)==conj(x)
 log('group counts',counts,'nonzero',[len(a) for a in C])
 GR=[metricC(c,G,'right') for c in C];GL=[metricC(c,G,'left') for c in C]
 S={};T=[[Z for _ in range(8)] for _ in range(8)]
 def term(name,Y,Zs,factor):
  s=[[dot(y,z) for z in Zs] for y in Y]
  assert all(s[i][j]==conj(s[j][i]) for i in range(8) for j in range(8))
  S[name]=[[list(map(str,x)) for x in row] for row in s]
  for i in range(8):
   for j in range(8):T[i][j]=add(T[i][j],sc(s[i][j],factor))
 term('K_up',[left(B['K_up'],c) for c in C],GR,F(1))
 term('K_dn',GL,[right(B['K_dn'],c) for c in C],F(1))
 for x in (0,1):
  r=(x,0);Y=[left(B[f'A_1_{x}_0'],c) for c in C];ZZ=[right(B[f'A_-1_{x}_0'],c) for c in C]
  term(f'AaAb_{r}',Y,ZZ,F(18*4,36**2))
  term(f'AaG_{r}',Y,GR,F(18*4,36)*F(old['n0'][str((-1,r))]))
  term(f'GAb_{r}',GL,ZZ,F(18*4,36)*F(old['n0'][str((1,r))]))
  log('cross terms rep',r,'sparse products',sum(map(len,Y)),sum(map(len,ZZ)))
  del Y,ZZ
 assert T[0][0]==Z and all(T[i][j]==conj(T[j][i]) for i in range(8) for j in range(8))
 assert sumi(T[0][j] for j in range(1,8))==(V,0)
 assert sumi(T[i][j] for i in range(1,8) for j in range(1,8))==(W,0)
 assert all(T[i][i][1]==0 for i in range(8))
 R=[[real(x) for x in row] for row in T];assert R==list(map(list,zip(*R)))
 old_tau=json.loads((P/'tau.json').read_text());tau=F(old_tau['q_numerator'],old_tau['q_denominator'])
 co=[F(1)]+[-tau]*7
 N0=sum(co[i]*co[i]*n[i] for i in range(8))
 H0=sum(co[i]*R[i][j]*co[j] for i in range(8) for j in range(8))
 E0=mu+H0/N0
 assert E0==F(json.loads((P/'exact.json').read_text())['raw_total'])
 log('all exact controls match previous 2D Rayleigh')
 nmax=max(n);exps=[]
 for x in n:
  if not x:exps.append(None);continue
  e=0
  while (x<<(2*e))<nmax:e+=1
  assert nmax<=x*(1<<(2*e))<4*nmax and (e==0 or x*(1<<(2*(e-1)))<nmax)
  exps.append(e)
 out=dict(groups=8,counts=counts,nonzero=[len(c) for c in C],norms=list(map(str,n)),T=[[list(map(str,x)) for x in row] for row in T],R=[list(map(str,row)) for row in R],S=S,mu=str(mu),V=str(V),W=str(W),parent_2D_raw=str(E0),parent_2D_norm=str(N0),parent_2D_centered=str(H0),nmax=str(nmax),scale_exponents=exps)
 Path('projected.json').write_text(json.dumps(out,indent=2)+'\n')
 log('projection frozen',exps)
def propose():
 import numpy as np
 p=json.loads(Path('projected.json').read_text());n=list(map(int,p['norms']));R=[list(map(F,row)) for row in p['R']]
 e=p['scale_exponents'];active=[i for i in range(8) if n[i]]
 h=[1<<e[i] for i in active];Nmax=int(p['nmax'])
 norm=np.array([float(F(n[i]*h[x]**2,Nmax)) for x,i in enumerate(active)]);assert np.all((norm>=1)&(norm<=4))
 A=np.zeros((len(active),len(active)))
 for x,i in enumerate(active):
  for y,j in enumerate(active[x:],x):
   A[x,y]=A[y,x]=float(R[i][j]*h[x]*h[y]/Nmax)/np.sqrt(norm[x]*norm[y])
 assert np.all(np.isfinite(A)) and np.array_equal(A,A.T)
 eig,v=np.linalg.eigh(A);c=v[:,0].copy();a=c/np.sqrt(norm);imax=int(np.argmax(np.abs(a)))
 if a[imax]<0:a=-a;c=-c
 assert np.all(np.isfinite(a)) and a[imax]>0
 m=F.from_float(float(a[imax]));q=[]
 for xx in a:
  x=F.from_float(float(xx))*2**40/m;y=abs(x);k,r=divmod(y.numerator,y.denominator)
  if 2*r>=y.denominator:k+=1
  q.append(k if x>=0 else -k)
 assert max(map(abs,q))==2**40
 np.savez('ritz-native.npz',v=c,a=a,lowest=eig[0],active=np.array(active))
 Path('scalar.json').write_text(json.dumps(dict(active=active,q=q,scale_exponents=e,max_index=imax,grid=2**40),indent=2)+'\n')
 log('sole proposal frozen no Rayleigh score')
def score():
 p=json.loads(Path('projected.json').read_text());c=json.loads(Path('scalar.json').read_text())
 n=list(map(int,p['norms']));R=[list(map(F,row)) for row in p['R']];e=p['scale_exponents']
 assert c['active']==[i for i in range(8) if n[i]] and c['scale_exponents']==e and max(map(abs,c['q']))==2**40
 a=[0]*8
 for i,q in zip(c['active'],c['q']):a[i]=q*(1<<e[i])
 N=sum(a[i]*a[i]*n[i] for i in range(8));H=sum(a[i]*R[i][j]*a[j] for i in range(8) for j in range(8));assert N>0
 E=F(p['mu'])+H/N;t=E*10**10;k=-((-t.numerator)//t.denominator);U=F(k,10**10)
 assert E<=U and U-E<F(1,10**10) and E>=F('-31.791384')
 prev=F(p['parent_2D_raw'])
 out=dict(raw_total=str(E),outward_total=str(U),outward_display=f'{k/10**10:.10f}',raw_display=float(E),N=str(N),centered_H=str(H),parent_raw=str(prev),improvement=str(prev-E),improvement_display=float(prev-E),material_gate='-30',material_pass=E<=-30,stretch_gate='-303/10',stretch_pass=E<=F('-30.3'),known_lower='-31.791384',width=str(U-F('-31.791384')))
 Path('exact.json').write_text(json.dumps(out,indent=2)+'\n')
 log('exact final',out['outward_display'],'gain',out['improvement_display'],'material',out['material_pass'],'stretch',out['stretch_pass'])
mode=sys.argv[1]
if mode=='project':compute()
elif mode=='propose':propose()
elif mode=='score':score()
else:raise ValueError(mode)
