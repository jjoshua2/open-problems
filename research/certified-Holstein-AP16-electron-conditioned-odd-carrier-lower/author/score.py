from fractions import Fraction as F
from pathlib import Path
from math import lcm,isqrt,isfinite
from collections import Counter
import hashlib,json,time,os,sys
from curvature import h,d,vs,cells
def sha(n):return hashlib.sha256(Path(n).read_bytes()).hexdigest()
def dump(n,data):Path(n).write_text(json.dumps(data,indent=2)+'\n')
def rowsfile(n,lines):Path(n).write_text(''.join('\t'.join(map(str,row))+'\n' for row in lines))
QHASH=sha('q.tsv');assert QHASH=='1edc862db44e2a85926820913913d40fe7168f9ff793d8282ab963a604f82d55';candidate,n=Path('CANDIDATE.sha256').read_text().split();assert n=='q.tsv' and candidate==QHASH
assert sha('odd-bounds.json')==sha('../ap16_coherent_odd_design/odd-bounds.json') and sha('shape.json')=='b7522e89c31ed7ee630676352e3b3e97480b35bb599fea2a71669c9d7e582ea8' and sha('curvature.json')==sha('../ap16_coherent_boundarysafe_design/curvature.json')
source=Path('source-AP16.json').read_bytes()
assert hashlib.sha1(b'blob '+str(len(source)).encode()+b'\0'+source).hexdigest()=='54f057a69cddb4f83335aaa892a93ed674f05012'
p0=json.loads(source);assert p0['instance_id']=='Holstein/chain_16_A_f8_w1_g1.5' and p0['n_sites']==16 and p0['boundary']=='A' and p0['params']==dict(t=1,w=1,g=1.5,spinless=True,N=8)
N=16;K=17;FULL=(1<<N)-1
def rotate(s,i):return ((s<<i)&FULL)|(s>>(N-i))
def reflect(s):return sum(((s>>i)&1)<<(N-1-i) for i in range(N))
def orbit(s):return {v for i in range(N) for z in (s,reflect(s)) for u in (rotate(z,i),) for v in (u,u^FULL)}
reps={};masks={}
for s in range(1<<N):
 if s.bit_count()!=8 or s in masks:continue
 o=orbit(s);assert s==min(o) and all(v.bit_count()==8 for v in o)
 reps[s]=len(o)
 for v in o:assert v not in masks;masks[v]=s
assert len(masks)==12870 and len(reps)==257
q=dict(tuple(map(int,r.split())) for r in Path('q.tsv').read_text().splitlines())
assert q.keys()==reps.keys() and max(q.values())==10**12 and min(q.values())>0
rr=sorted(reps);idx={s:i for i,s in enumerate(rr)}
def edges(s):
 r=[]
 for i in range(N):
  j=(i+1)%N
  if not ((s>>i)^(s>>j))&1:r.append(None);continue
  n=sum((s>>k)&1 for k in range(min(i,j)+1,max(i,j)))
  assert (-1)**n*(-1 if (i,j)==(15,0) else 1)==1
  r.append(masks[s^(1<<i)^(1<<j)])
 return r
assert sum(sum(t is not None for t in edges(s)) for s in masks)==109824
E={s:edges(s) for s in rr}
expected=''.join('\t'.join(map(str,[s,reps[s]]+[idx[t] if t is not None else -1 for t in E[s]]))+'\n' for s in rr)
assert expected==Path('graph.tsv').read_text()
a=F(3,67);bl=4*sum((a**(2*j+1)/F(2*j+1) for j in range(12)),F(0));bu=bl+4*a**25/(25*(1-a*a));assert 0<bl<bu<F(1,4)
B=10**40;z=isqrt(32*B*B//35);sl=F(z,B);su=F(z+1,B);assert sl*sl<=F(32,35)<su*su
P=[];PL=[]
for j in range(-16,17):
 m,odd=divmod(j,2);r=F(35,32)**(-m);lo,hi=(r*sl,r*su) if odd else (r,r)
 assert lo*lo<=F(35,32)**(-j)<=hi*hi and lo>0
 PL.append(lo);P.append(hi)
ks=list(range(-8,9));X=[F(k,8) for k in ks]
U0=[bu*(1-x)+F(9,16)*x for x in X]
UA=[2*x-2*x*x for x in X]
D=[[x+y-2*x*y for y in X] for x in X]
R=[[-d(x)*h(y)-d(y)*h(x)+32*vs[k,l] for l,y in zip(ks,X)] for k,x in zip(ks,X)]
dump('base-factors.json',dict(beta_lower=str(bl),beta_upper=str(bu),sqrt_B=str(B),sqrt_z=str(z),sqrt_lower=str(sl),sqrt_upper=str(su),p_lower=list(map(str,PL)),p_upper=list(map(str,P)),unary0=list(map(str,U0)),unary_alpha=list(map(str,UA)),delta=[[str(v) for v in r] for r in D],g=[[str(v) for v in r] for r in R],alpha_interpolation='1/8'))

shape=json.loads(Path('shape.json').read_text());alpha,delta,g=map(F,[shape['alpha'],shape['delta'],shape['g']])
assert (alpha,delta,g)==(F(99308547,1073741824),F(0),F(38625393,1073741824))
odd=json.loads(Path('odd-bounds.json').read_text());assert F(odd['eta'])==F(1,8)
assert list(map(F,odd['beta']))==[bl,bu] and int(odd['sqrt_B'])==B and int(odd['sqrt_z'])==z
assert all(list(map(F,odd['exp_grid'][str(j)]))==[PL[j+16],P[j+16]] for j in range(-16,17))
AU=[F(odd['drift_corrected'][str(k)]) for k in ks]
HP=[[F(odd['hop_corrected'][str((k,l))]) for l in ks] for k in ks]
assert all(z>0 for row in HP for z in row)
# Independent pointwise verification of all grid ratios/corrections against frozen table.
eta=F(1,8)
H=lambda x:x*(1-x*x)**2
Hp=lambda x:1-6*x*x+5*x**4
for i,k in enumerate(ks):
 x=X[i];den=1+eta*H(x);assert den>=F(7,8)
 assert AU[i]==eta*(1-x)*Hp(x)/den+F(odd['unary_vertex'][str(k)])
 for j,l in enumerate(ks):
  y=X[j];den2=1+eta*H(y);assert den2>=F(7,8)
  f=(1-eta*H(x))/den*(1-eta*H(y))/den2
  assert HP[i][j]==P[k+l+16]*f+F(odd['hop_vertex'][str((k,l))])
for k in range(-8,8):
 c=F(odd['unary_cells'][str(k)]['C'])
 assert c>=0 and all(F(odd['unary_vertex'][str(i)])>=c for i in (k,k+1))
 for l in range(-8,8):
  kx,ky,c=map(F,odd['hop_cells'][str((k,l))]);assert kx>=0 and ky>=0 and c==F(1,8)**2*(kx+ky)/8
  assert all(F(odd['hop_vertex'][str((i,j))])>=c for i in (k,k+1) for j in (l,l+1))
u=[x+alpha*y+v for x,y,v in zip(U0,UA,AU)]
d0=[[delta*x for x in row] for row in D];r0=[[g*x for x in row] for row in R];ae=alpha/8
M=lcm(*(x.denominator for x in u+[z for row in HP+d0+r0 for z in row]+[ae]))
U=[int(x*M) for x in u];PI=[[int(x*M) for x in row] for row in HP];DI=[[int(x*M) for x in row] for row in d0];RI=[[int(x*M) for x in row] for row in r0];AE=int(ae*M)
assert all(F(z,M)==x for z,x in zip(U+[z for row in PI+DI+RI for z in row]+[AE],u+[z for row in HP+d0+r0 for z in row]+[ae]))
dump('factors.json',dict(M=str(M),M_bits=M.bit_length(),unary=list(map(str,U)),hop=[[str(x) for x in r] for r in PI],delta=[[str(x) for x in r] for r in DI],g=[[str(x) for x in r] for r in RI],alpha_interp=str(AE),eta=str(eta)))
rows=[];globalmax=None;globals=None;globalpath=None
for s in rr:
 es=E[s];UN=[x*q[s] for x in U]
 ED=[[[q[s]*((1 if t is None else -1)*DI[l][k]+RI[l][k])+(0 if t is None else q[t]*PI[l][k]) for k in range(K)] for l in range(K)] for t in es]
 best=None;bp=None
 for k0 in range(K):
  v={k0:(UN[k0],(k0,))}
  for i in range(1,N):
   nv={}
   for k in range(K):
    z,path=min(((a+ED[i-1][l][k],path) for l,(a,path) in v.items()),key=lambda x:(-x[0],x[1]))
    nv[k]=(z+UN[k],path+(k,))
   v=nv
  z,path=min(((a+ED[N-1][l][k0],path) for l,(a,path) in v.items()),key=lambda x:(-x[0],x[1]))
  if best is None or z>best or (z==best and path<bp):best,bp=z,path
 assert best==sum(UN[k] for k in bp)+sum(ED[i][bp[i]][bp[(i+1)%N]] for i in range(N))
 best+=AE*q[s];val=F(best,M*q[s])
 # Direct rational witness equality from distinct coefficient expression.
 witness=ae+sum(u[k] for k in bp)
 for i,t in enumerate(es):
  k,l=bp[i],bp[(i+1)%N]
  witness+=(1 if t is None else -1)*d0[k][l]+r0[k][l]
  if t is not None:witness+=F(q[t],q[s])*HP[k][l]
 assert val==witness
 rows.append((s,best,str(val),*[k-8 for k in bp]))
 if globalmax is None or val>globalmax:globalmax,globals,globalpath=val,s,bp
rowsfile('rows.tsv',rows)
rho=globalmax;lower=-9-rho;out=F((lower*10**6)//1,10**6);assert out<=lower<out+F(1,10**6)
result=dict(q_sha=QHASH,shape_sha=sha('shape.json'),eta=str(eta),alpha=str(alpha),delta=str(delta),g=str(g),raw_masks=len(masks),reps=len(reps),directed_edges=109824,rep_corr_bonds=len(reps)*N,full_corr_bonds=len(masks)*N,rows_sha=sha('rows.tsv'),factors_sha=sha('factors.json'),rho=str(rho),rho_display=float(rho),global_s=globals,global_k=[k-8 for k in globalpath],exact_lower=str(lower),outward_lower=str(out),outward_display=float(out),primary=out>=F('-23.28'),secondary=out>F('-23.335842'),prior_lower='-23.335842',no_spectral_pole=True,full_infinite=True,same_frozen_q=True)
dump('result.json',result);print(json.dumps(result,indent=2),flush=True)
