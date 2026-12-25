import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
from itertools import combinations,permutations,product
from collections import defaultdict
from fractions import Fraction as F
from math import lcm
import json,numpy as np
from geom import patterns,adj
from twocopy_basis import init
from threecopy_basis import build
alpha=F(-8439,20000);beta=F(382735,10**7);gamma=F(-398584,10**7);assert beta>=0
assert max(alpha+2*beta+gamma*q for q in [1,-2])<-F(1,4)
T={ (r['N'],tuple(r['p'])):r for r in json.load(open('threecopy_rows.json'))}
rows=[]
def certify(M,den,target,Id):
 assert np.array_equal(M,M.T)
 A=M-int(den*target)*Id
 assert (den*target).denominator==1 and np.array_equal(A,A.T)
 n=len(A);ev=float(np.linalg.eigvalsh(A.astype(float))[0]);assert ev>0,(n,ev)
 L=np.linalg.cholesky(A.astype(float)-max(.125,ev/3)*np.eye(n))
 for bits in [7,9,11,13,15,17,19]:
  sc=1<<bits;Q=np.rint(L*sc).astype(np.int64);mx=max(sum(int(x)**2 for x in r)for r in Q);mm=int(np.abs(A).max())*sc**2
  if mx+mm>=2**61 or n*(mx+mm)>=2**63:continue
  R=A*sc**2-Q@Q.T;mar=int(np.min(2*np.diag(R)-np.abs(R).sum(axis=1)))
  if mar>0:return bits,mar
 raise ValueError((n,ev))
for N,sets,E,pats in patterns(4):
 Qs=defaultdict(set)
 for S in sets:
  m=[[adj(p,q)for q in S]for p in S];color=list(map(sum,m));bins=[[i for i in range(N)if color[i]==c]for c in sorted(set(color))]
  p=min(tuple(m[z[i]][z[j]]for i,j in E)for v in product(*(permutations(b)for b in bins))for z in [sum(v,())]);Qs[p].add(sum(1 if x%2 else -2 for x,y in S))
 assert set(Qs)==pats
 coeffs={tuple(r['p']):r['coeff']for r in json.load(open(f'prod{N}.json'))}
 maps,ops,Id,words,current_cross=init(N);cur={i:current_cross([words(*i,a)for a in range(3)])for i in E}
 for p in sorted(pats):
  edge={e for e,w in zip(E,p)if w};t=sum(all(e in edge for e in combinations(T0,2))for T0 in combinations(range(N),3));g=2*N-3*len(edge)+6*t
  q=min(Qs[p]);target=alpha*N+beta*g+gamma*q
  if (N,p) in T:
   co=T[N,p]['coeff'];assert len(co)==len(E)+N and all(type(x)==int and x>=0 for x in co)
   maps3,compress,dot,words3,current,states=build(N)
   for par,m in enumerate(maps3):
    I=compress(states,np.ones(len(states),np.int64),m);M=np.zeros_like(I)
    for a,b in combinations(range(3),2):
     for i in range(N):M-=4000*dot(i+a*N,i+b*N,m)
     for (i,j),w in zip(E,p):
      if w:M-=2000*(dot(i+a*N,j+b*N,m)+dot(j+a*N,i+b*N,m))
    for a in range(3):
     for (i,j),w in zip(E,p):
      if w:M+=4000*dot(i+a*N,j+a*N,m)
    C=[current([words3(*i,a)for a in range(3)],m)for i in E]
    for i in range(N):
     wordslist=[[]for _ in range(3)]
     for j in range(N):
      if i!=j and p[E.index(tuple(sorted((i,j))))]:
       for a in range(3):wordslist[a]+=words3(i,j,a)
     C.append(current(wordslist,m))
    for k,c in zip(co,C):M-=k*c
    den=lcm(48000,target.denominator);assert int(np.abs(M).max())*(den//48000)<2**60
    bits,mar=certify(M*(den//48000),den,target,I)
    rows.append(dict(N=N,p=p,g=g,q_values=sorted(Qs[p]),target=str(target),replicas=3,par=par,bits=bits,margin=mar))
  else:
   co=coeffs[p];assert len(co)==len(E)+N and all(type(x)==int and x>=0 for x in co)
   terms=[(F(-1,4),[op[i,i+N]for op in ops])for i in range(N)]
   for (i,j),w,k in zip(E,p,co):
    if w:terms.append((F(1,8),[op[i,j]+op[i+N,j+N]-op[i,j+N]-op[j,i+N]for op in ops]))
    if k:terms.append((F(-k,16000),cur[i,j]))
   for i,k in enumerate(co[len(E):]):
    if not k:continue
    W=[[]for _ in range(3)]
    for j in range(N):
     if i!=j and p[E.index(tuple(sorted((i,j))))]:
      for a in range(3):W[a]+=words(i,j,a)
    terms.append((F(-k,16000),current_cross(W)))
   den=lcm(target.denominator,*(z.denominator for z,_ in terms))
   for b,I in enumerate(Id):
    ab=sum(abs(int(den*z))*int(np.abs(v[b]).max())for z,v in terms);assert ab<2**60
    M=sum(int(den*z)*v[b]for z,v in terms)
    bits,mar=certify(M,den,target,I)
    rows.append(dict(N=N,p=p,g=g,q_values=sorted(Qs[p]),target=str(target),replicas=2,par=b,bits=bits,margin=mar))
  print(N,p,'target',target,'PASS',flush=True)
assert len(rows)==11
Path('exact_rows.json').write_text(json.dumps(rows,indent=2)+'\n')
