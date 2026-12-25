"""Independent tV audit: polynomial spectral projectors, explicit CAR transitions,
integer Gram residuals, actual finite bond identities, and exact total units."""
from fractions import Fraction as F
from itertools import product,combinations,permutations
from collections import Counter
from math import lcm
from pathlib import Path
import json,re,csv
import numpy as np

src=Path('../tv_certificates.js').read_text();cases=json.loads(re.search(r'const cases=(\[.*?\]);\nfunction coverage',src,re.S).group(1));inp=json.load(open('inputs.json'));meta={r['id']:r for r in inp['rows']}
assert len(cases)==len(meta)==14 and set(meta)=={x['id'] for x in cases}

def bonds(kind,L):
 if kind=='chain':
  return {tuple(sorted((i,(i+1)%L))) for i in range(L)}
 def sid(x,y):return (y%L)*L+x%L
 return {tuple(sorted((sid(x,y),sid(x+dx,y+dy)))) for x,y in product(range(L),repeat=2) for dx,dy in [(1,0),(0,1)]}

def projector(L,N):
 # Independent of trigonometric product formula in JS: derive all spectral
 # projectors as exact polynomials of actual integer one-body hopping.
 S=L*L;T=np.zeros((S,S),dtype=object);I=np.eye(S,dtype=object)
 for i,j in bonds('square',L):T[i,j]=T[j,i]=-1
 candidates=(-4,-2,0,2,4) if L==4 else (-4,-3,-2,-1,0,1,2,3,4)
 allp=[]
 for e in candidates:
  d=1;A=I.copy()
  for f in candidates:
   if f!=e:A=A@(T-f*I);d*=e-f
  if d<0:d=-d;A=-A
  assert np.array_equal(A,A.T) and np.array_equal(A@A,d*A) and np.array_equal(T@A,e*A)
  n=int(np.trace(A));assert n%d==0 and n>=0;allp.append((e,int(n//d),A,d))
 D=lcm(*(x[3] for x in allp));assert np.array_equal(sum(A*(D//d) for e,n,A,d in allp),D*I)
 for i,(e,n,A,d) in enumerate(allp):
  for f,m,B,b in allp[i+1:]:assert np.all(A@B==0)
 spectrum=[e for e,n,A,d in allp for _ in range(n)];assert len(spectrum)==S and spectrum==sorted(spectrum);K=sum(spectrum[:N]);gap=spectrum[N]-spectrum[N-1];assert gap>0
 P=sum(A*(D//d) for e,n,A,d in allp if e<=spectrum[N-1]);assert np.array_equal(P@P,D*P) and int(np.trace(P))==N*D and np.array_equal(P,P.T) and int(np.trace(T@P))==D*K
 print('INDEPENDENT PROJECTOR',L,N,'spectral blocks',[(e,n) for e,n,A,d in allp], 'den',D,'rank',N,'K',K,'gap',gap,flush=True)
 return T,P,D,K,gap

def det_int(A):
 n=len(A)
 return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))*__import__('functools').reduce(lambda a,b:a*b,(int(A[i][j]) for i,j in enumerate(p)),1) for p in permutations(range(n)))

def temple(L,N,V):
 _,P,D,K,gap=projector(L,N);E=sorted(bonds('square',L));cache={}
 def moment(s):
  s=tuple(sorted(set(s)))
  if s not in cache:cache[s]=F(det_int([[P[i,j] for j in s] for i in s]),D**len(s))
  return cache[s]
 mean=sum((moment(e) for e in E),F(0));second=sum((moment(e+f) for e in E for f in E),F(0));var=second-mean*mean;assert var>=0
 # Temple: K+gap <= first-excited energy of H=H0+VW since W>=0;
 # trial H0 ground has mean K+V mean, variance V² var.
 assert gap>V*mean
 lo=K+V*mean-V*V*var/(gap-V*mean)
 print('TEMPLE',L,N,V,'mean',mean,'variance',var,'lo',lo,flush=True)
 return lo,mean,var

def annihilate(s,i):
 if not (s>>i)&1:return None
 return s^(1<<i),(-1)**(s&((1<<i)-1)).bit_count()
def create(s,i):
 if (s>>i)&1:return None
 return s|(1<<i),(-1)**(s&((1<<i)-1)).bit_count()
def hop(s,i,j):
 a=annihilate(s,j)
 if a is None:return None
 b=create(a[0],i)
 if b is None:return None
 return b[0],a[1]*b[1]

def local_problem(kind,V100,a100,centered):
 X,Y=(8,1) if kind=='chain' else (3,3);M=X*Y;coords=list(product(range(Y),range(X)));ix={p:i for i,p in enumerate(coords)};E=[]
 for i,(y,x) in enumerate(coords):
  for a,b in ((y,x+1),(y+1,x)):
   if (a,b) in ix:E.append((i,ix[a,b]))
 scale=2400 if centered else 600;Q=[];negative_links=0;positive_links=0
 for n in range(M+1):
  states=[sum(1<<i for i in p) for p in combinations(range(M),n)];loc={s:i for i,s in enumerate(states)};A=np.zeros((len(states),len(states)),dtype=np.int64)
  for col,s in enumerate(states):
   for i,j in E:
    x=(s>>i)&1;y=(s>>j)&1;A[col,col]+=V100*6*((2*x-1)*(2*y-1) if centered else x*y)
    for p,q in [(i,j),(j,i)]:
     z=hop(s,p,q)
     if z is not None:
      t,sign=z;assert t in loc;v=-a100*(24 if centered else 6)*sign;A[loc[t],col]+=v;negative_links+=v<0;positive_links+=v>0
  assert np.array_equal(A,A.T);Q.append(A)
 print('LOCAL CAR',kind,'V100',V100,'a100',a100,'centered',centered,'directed offdiag sign counts',negative_links,positive_links,flush=True)
 return Q,M,E,scale*(7 if kind=='chain' else 6)

def certify(A,b):
 n=len(A);M=A-b*np.eye(n,dtype=np.int64);S=10**6
 # Cholesky only proposes factor; exact int64 dot products checked safe by
 # Python arbitrary-precision sum-of-squares and row norms.
 R=np.rint(np.linalg.cholesky(M.astype(float)-.5*np.eye(n))*S).astype(np.int64)
 norm=max(sum(int(v)**2 for v in row) for row in R);assert norm<2**62
 assert int(np.max(abs(M)))*S*S+norm<2**63
 G=R@R.T;D=M*S*S-G
 assert np.array_equal(D,D.T)
 margin=min(int(D[i,i])-sum(abs(int(D[i,j])) for j in range(n) if j!=i) for i in range(n));assert margin>=0
 return margin

def coverage(kind,L,M,E):
 S=L if kind=='chain' else L*L;C=Counter();sites=Counter()
 X,Y=(8,1) if kind=='chain' else (3,3)
 for x,y in product(range(L),range(1 if kind=='chain' else L)):
  loc=[(x+i)%L if kind=='chain' else ((y+i//X)%L)*L+(x+i%X)%L for i in range(M)]
  assert len(set(loc))==M
  sites.update(loc);C.update(tuple(sorted((loc[i],loc[j]))) for i,j in E)
 ed=bonds(kind,L);d=7 if kind=='chain' else 6;assert C=={e:d for e in ed} and sites=={i:M for i in range(S)}
 print('COVERAGE',kind,L,'physical edges',len(ed),'each',d,'site cover',M,flush=True)

def free_lower(L,N):
 if L==6:coslo=[F(1),F(1,2),F(-1,2),F(-1),F(-1,2),F(1,2)];coshi=coslo
 else:
  assert L==8;l,h=F(707106,10**6),F(707107,10**6);assert l*l<F(1,2)<h*h
  coslo=[F(1),l,F(0),-h,F(-1),-h,F(0),l];coshi=[F(1),h,F(0),-l,F(-1),-l,F(0),h]
 # Every one-particle energy has a rigorous lower endpoint. Sorting endpoints
 # and summing N smallest cannot exceed true N lowest-energy fermion sum.
 lo=sorted(-2*(a+b) for a,b in product(coshi,repeat=2));return sum(lo[:N],F(0))

def verify_cluster(case):
 L,N,shape,V100,a100,centered=case['L'],case['N'],case['shape'],case['V100'],case['a100'],case['centered'];S=L if shape=='chain' else L*L
 A,M,E,D=local_problem(shape,V100,a100,centered);coverage(shape,L,M,E)
 B=case['B'];assert len(B)==M+1
 margins=[certify(m,b) for m,b in zip(A,B)];mu=F(*case['mu']);assert min(margins)>=0
 # sum local sector inequality q >= B[n] >= lambda + mu*(n-M*N/S)
 # over all S translates; sum n = M*N. Hamiltonian normalization D accounts
 # for edge coverage. Mode-permuted local Fock operators embed in full CAR
 # algebra, even hopping acts identically on spectator sectors.
 e=min(F(b)-mu*(n-F(M*N,S)) for n,b in enumerate(B))/D
 if a100!=100:e+=F(100-a100,100)*free_lower(L,N)/S
 if centered:
  z=2 if shape=='chain' else 4;V=F(V100,100);e+=V*(F(z*N,2*S)-F(z,8))
 print('EXACT LOCAL FLOOR',case['id'],'min residual',min(margins),'per',e,'total',e*S,flush=True)
 return e*S

if __name__=='__main__':
 # Rebuild all fourteen independently, not merely one exemplar.
 expected={'tV/chain_32_P_16_1':'-9449/525','tV/chain_32_P_16_2':'-7801/525','tV/chain_32_P_16_4':'-5336/525','tV/square_16_P_5_0.01':'-172513/14400','tV/square_16_P_5_0.1':'-17003/1440','tV/square_16_P_5_1':'-3687/325','tV/square_16_P_5_10':'-36773/3600','tV/square_36_P_13_0.01':'-125143/4480','tV/square_36_P_13_0.1':'-439/16','tV/square_36_P_13_1':'-10811/400','tV/square_36_P_13_10':'-4151/200','tV/square_64_P_32_1':'-360823507/9000000','tV/square_64_P_32_2':'-2216/75','tV/square_64_P_32_4':'-3881/225'}
 rows=[]
 for c in cases:
  r=meta[c['id']];S=c['L'] if c['shape']=='chain' else c['L']**2;assert r['n']==S and r['boundary']=='P' and r['lattice']==c['shape'] and int(r['params']['Nf'])==c['N'] and F(str(r['params']['V']))==F(c['V100'],100) and r['sha']==c['sha']==r['tree_sha']
  if 'templeV' in c:
   assert c['templeV']<=c['V100'];lo,mean,var=temple(c['L'],c['N'],F(c['templeV'],100));key='Temple + monotone positive V' if c['templeV']<c['V100'] else 'Temple closed shell'
  else:lo=verify_cluster(c);key='local CAR cluster + affine particle constraint'
  assert lo==F(expected[c['id']]),(c['id'],lo,expected[c['id']]);e=r['best'].get('exact') or r['best'].get('variational');assert e and float(lo)<=e['energy']
  cal=e['sigma'] is None and e['method']=='ED';rows.append({'id':c['id'],'sites':S,'Nf':c['N'],'V':str(F(c['V100'],100)),'total_lower':str(lo),'site_lower':str(lo/S),'proof':key,'comparator_method':e['method'],'comparator_total':e['energy'],'comparator_sigma':e['sigma'],'comparator_verified':e['verified'],'variational_total':(r['best'].get('variational') or {}).get('energy',''),'variational_verified':(r['best'].get('variational') or {}).get('verified',''),'classification':'deterministic ED calibration' if cal else 'stochastic comparator, new deterministic floor','source_blob_sha':r['sha']})
  print('MATCH',c['id'],lo,float(lo/S),rows[-1]['classification'],flush=True)
 with open('audit_bounds.csv','w') as f:w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
 print('PASS',len(rows),'ED calibration',sum(r['classification'].startswith('deterministic') for r in rows),'new stochastic comparator floors',sum(r['classification'].startswith('stochastic') for r in rows),flush=True)
