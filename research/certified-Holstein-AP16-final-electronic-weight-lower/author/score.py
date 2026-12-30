from fractions import Fraction as F
from pathlib import Path
from math import lcm,isqrt,isfinite
from collections import Counter
import hashlib,json,time,os,sys
from curvature import h,d,vs,cells
def sha(n):return hashlib.sha256(Path(n).read_bytes()).hexdigest()
def dump(n,data):Path(n).write_text(json.dumps(data,indent=2)+'\n')
def rowsfile(n,lines):Path(n).write_text(''.join('\t'.join(map(str,row))+'\n' for row in lines))
QHASH=sha('q.tsv');candidate,n=Path('CANDIDATE.sha256').read_text().split();assert n=='q.tsv' and candidate==QHASH
assert sha('seed-q.tsv')=='a79e2521af6dad2eeb4972eeb789804cb150026d4bc4e69459daf04d9551b7c7' and sha('shape.json')=='b7522e89c31ed7ee630676352e3b3e97480b35bb599fea2a71669c9d7e582ea8' and sha('curvature.json')==sha('../ap16_coherent_boundarysafe_design/curvature.json')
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
def affine(s,path):
 assert len(path)==N and all(0<=k<K for k in path)
 b0=sum(U0[k] for k in path);ba=sum(UA[k] for k in path)+F(1,8);bd=F(0);bg=F(0)
 for i,t in enumerate(E[s]):
  k,l=path[i],path[(i+1)%N];bd+=(1 if t is None else -1)*D[k][l];bg+=R[k][l]
  if t is not None:b0+=F(q[t],q[s])*P[k+l]
 return b0,ba,bd,bg
def evalrow(a,b):return a[0]+sum(x*y for x,y in zip(a[1:],b))
def makekey(s,path):return (s,tuple(path))
def separation(params,n):
 alpha,delta,g=params
 u=[x+alpha*y for x,y in zip(U0,UA)];d0=[[delta*x for x in row] for row in D];r0=[[g*x for x in row] for row in R];aerr=alpha/8
 M=lcm(*(x.denominator for x in u+P+[z for row in d0+r0 for z in row]+[aerr]))
 U=[int(x*M) for x in u];PI=[int(x*M) for x in P];DI=[[int(x*M) for x in row] for row in d0];RI=[[int(x*M) for x in row] for row in r0];AE=int(aerr*M)
 assert all(F(z,M)==x for z,x in zip(U+PI+[z for row in DI+RI for z in row]+[AE],u+P+[z for row in d0+r0 for z in row]+[aerr]))
 out=[];new={};globalmax=None;globals=None;globalpath=None
 for s in rr:
  es=E[s];UN=[x*q[s] for x in U]
  ED=[[[q[s]*((1 if t is None else -1)*DI[l][k]+RI[l][k])+(0 if t is None else q[t]*PI[l+k]) for k in range(K)] for l in range(K)] for t in es]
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
  best+=AE*q[s];val=F(best,M*q[s]);a=affine(s,bp);assert evalrow(a,params)==val
  out.append((s,best,str(val),*[k-8 for k in bp],*map(str,a)));new[s,bp]=a
  if globalmax is None or val>globalmax:globalmax,globals,globalpath=val,s,bp
 rowsfile(f'round{n:02d}-rows.tsv',out)
 dump(f'round{n:02d}-factors.json',dict(M=str(M),unary=list(map(str,U)),edge=list(map(str,PI)),delta=[[str(x) for x in r] for r in DI],g=[[str(x) for x in r] for r in RI],alpha_interp=str(AE)))
 return new,globalmax,globals,globalpath

shape=json.loads(Path('shape.json').read_text());alpha,delta,g=map(F,[shape['alpha'],shape['delta'],shape['g']]);params=(alpha,delta,g)
assert params==(F(99308547,1073741824),F(0),F(38625393,1073741824))
native={int(r.split()[0]):F(float(r.split()[1])) for r in Path('native.tsv').read_text().splitlines()}
for s,v in q.items():
 x=native[s]*10**12;assert v==(2*x.numerator+x.denominator)//(2*x.denominator)
# Compare proposal's fixed rational-directed tables exactly to coefficients rebuilt here.
assert Path('proposal-unary.tsv').read_text()==''.join(f'{k}\t{float(U0[i]+alpha*UA[i]):.17g}\n' for i,k in enumerate(ks))
assert Path('proposal-edges.tsv').read_text()==''.join(f'{j}\t{float(P[j+16]):.17g}\n' for j in range(-16,17))
assert Path('proposal-pairs.tsv').read_text()==''.join(f'{k}\t{l}\t{float(g*R[i][j]):.17g}\n' for i,k in enumerate(ks) for j,l in enumerate(ks))
assert Path('proposal-shift.tsv').read_text()==f'{float(32+alpha/8):.17g}\n'
_,rho,gs,gpath=separation(params,1)
lower=-9-rho;out=F((lower*10**6)//1,10**6);assert out<=lower<out+F(1,10**6)
result=dict(q_sha=QHASH,shape_sha=sha('shape.json'),alpha=str(alpha),delta=str(delta),g=str(g),rows_sha=sha('round01-rows.tsv'),factors_sha=sha('round01-factors.json'),rho=str(rho),rho_display=float(rho),global_s=gs,global_k=[k-8 for k in gpath],exact_lower=str(lower),outward_lower=str(out),outward_display=float(out),primary=out>=F('-23.35'),secondary=out>F('-23.385848'),prior_lower='-23.385848',no_spectral_pole=True,full_infinite=True)
dump('result.json',result);print(json.dumps(result,indent=2),flush=True)
