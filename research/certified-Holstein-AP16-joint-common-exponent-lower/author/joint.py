from fractions import Fraction as F
from pathlib import Path
from math import lcm,isqrt,isfinite
from collections import Counter
import hashlib,json,time,os,sys
from scipy.optimize import linprog
from scipy import __version__ as scipy_version
import numpy as np
from curvature import h,d,vs,cells
def sha(n):return hashlib.sha256(Path(n).read_bytes()).hexdigest()
def dump(n,data):Path(n).write_text(json.dumps(data,indent=2)+'\n')
def rowsfile(n,lines):Path(n).write_text(''.join('\t'.join(map(str,row))+'\n' for row in lines))
QHASH='a79e2521af6dad2eeb4972eeb789804cb150026d4bc4e69459daf04d9551b7c7'
assert sha('q.tsv')==QHASH and sha('curvature.json')==sha('../ap16_coherent_boundarysafe_design/curvature.json')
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
# Fixed parent archived maximizing paths + constant −8,0,+8.
oldrows=[r.split() for r in Path('../ap16_coherent_boundarysafe_author/rows.tsv').read_text().splitlines()]
assert len(oldrows)==257 and [int(r[0]) for r in oldrows]==rr
cuts={}
for row in oldrows:
 s=int(row[0]);path=tuple(int(k)+8 for k in row[3:]);a=affine(s,path)
 assert evalrow(a,(F(1,8),F(1,32),F(1,32)))==F(row[2])+F(1,64)
 cuts[s,path]=a
 for k in (0,8,16):cuts[s,(k,)*N]=affine(s,(k,)*N)
def cutrows(c):return [(s,*[k-8 for k in path],*map(str,c[(s,path)])) for s,path in sorted(c)]
rowsfile('initial-cuts.tsv',cutrows(cuts))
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
def quant(v):
 x=F(float(v))*2**32;sign=-1 if x<0 else 1;x=abs(x)
 return F(sign*((2*x.numerator+x.denominator)//(2*x.denominator)),2**32)
bounds=[(0,1/4),(0,1/8),(0,1/8),(None,None)]
opts=dict(presolve=True,maxiter=10000,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9,threads=1)
dump('protocol.json',dict(method='highs-ds',options=opts,bounds=bounds,rounds=24,scipy_version=scipy_version,initial_cut_count=len(cuts),q_sha=QHASH,threads={x:os.environ.get(x) for x in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']}))
start=time.monotonic()
for n in range(1,25):
 ordered=sorted(cuts);rowsfile(f'round{n:02d}-master.tsv',cutrows(cuts))
 C=np.array([[float(a[1]),float(a[2]),float(a[3]),-1.] for a in (cuts[k] for k in ordered)],dtype=np.float64)
 b=np.array([-float(cuts[k][0]) for k in ordered],dtype=np.float64)
 sol=linprog([0.,0.,0.,1.],A_ub=C,b_ub=b,bounds=bounds,method='highs-ds',options=opts)
 log=dict(round=n,master_sha=sha(f'round{n:02d}-master.tsv'),cuts=len(cuts),float_matrix_sha=hashlib.sha256(C.tobytes()+b.tobytes()).hexdigest(),status=int(sol.status),message=sol.message,success=bool(sol.success),nit=int(sol.nit),native=[float(x) for x in sol.x] if sol.x is not None else None)
 dump(f'round{n:02d}-solve.json',log)
 assert sol.status==0 and sol.success and len(sol.x)==4 and all(isfinite(x) for x in sol.x)
 params=tuple(quant(x) for x in sol.x[:3])
 assert all(0<=v<=F(str(hi)) for v,(_,hi) in zip(params,bounds))
 cf=dict(round=n,alpha=str(params[0]),delta=str(params[1]),g=str(params[2]),q_sha=QHASH,denominator=2**32,numerators=[int(v*2**32) for v in params])
 dump(f'round{n:02d}-parameters.json',cf)
 if n==24:
  dump('candidate.json',cf)
  Path('CANDIDATE.sha256').write_text(f"{sha('candidate.json')}  candidate.json\n{QHASH}  q.tsv\n")
  print('SOLE FINAL CANDIDATE FROZEN',sha('candidate.json'),flush=True)
 new,rho,gs,gpath=separation(params,n)
 novel=sum(k not in cuts for k in new)
 if n<24:
  for k,v in new.items():
   if k in cuts:assert cuts[k]==v
   cuts[k]=v
 result=dict(round=n,cut_count_after=len(cuts),novel=novel,rows_sha=sha(f'round{n:02d}-rows.tsv'),factors_sha=sha(f'round{n:02d}-factors.json'),rho=str(rho),rho_display=float(rho),global_s=gs,global_k=[k-8 for k in gpath],elapsed=time.monotonic()-start)
 dump(f'round{n:02d}-separation.json',result)
 print('round',n,'cuts',len(cuts),'novel',novel,'elapsed',round(time.monotonic()-start,3),flush=True)
 if n==24:
  lower=-9-rho;out=F((lower*10**6)//1,10**6);assert out<=lower<out+F(1,10**6)
  result.update(candidate_sha=sha('candidate.json'),q_sha=QHASH,exact_lower=str(lower),outward_lower=str(out),outward_display=float(out),primary=out>=F('-23.35'),secondary=out>F('-23.396809'),prior_lower='-23.396809',no_spectral_pole=True,full_infinite=True,lp_optimality_claim=False)
  dump('result.json',result);print(json.dumps(result,indent=2),flush=True)
