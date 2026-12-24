"""Exact fermion PSD verification. Floating eigensolver/Cholesky propose witnesses only."""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from itertools import product,combinations
from math import floor
import sys,json,csv,resource
import numpy as np
from scipy.sparse import coo_matrix,csr_matrix,diags
from scipy.sparse.linalg import eigsh
from scipy.linalg import cholesky
S=64;L=8;N=32
meta={r['id']:r for r in json.load(open('metadata_snapshot.json'))['rows']}
prior={r['id']:F(r['total_lower']) for r in csv.DictReader(open('prior_bounds.csv'))}
def coverage(w):
 X,Y,Q,q,alpha,V=(w[k] for k in ('X','Y','Q','q','alpha','V'));M=X*Y
 def phys(i,tx,ty,rot):
  x,y=i%X,i//X
  if rot:x,y=y,x
  return ((ty+y)%L)*L+(tx+x)%L
 edges={tuple(sorted((i,((i//L+dy)%L)*L+(i%L+dx)%L))) for i in range(S) for dx,dy in [(1,0),(0,1)]}
 for kind,coeff in [('hop',alpha),('zz',V*q)]:
  C=Counter()
  for x,y,rot in product(range(L),range(L),range(2)):
   loc=[phys(i,x,y,rot) for i in range(M)];assert len(set(loc))==M
   for i,j,v in w[kind]:C[tuple(sorted((loc[i],loc[j])))]+=v
  assert {e:v for e,v in C.items() if v}=={e:Q*coeff for e in edges if coeff}
 print('coverage',X,Y,V,'all physical NN pairs',len(edges),'weighted multiplier',Q,flush=True)
def hamiltonian(w,n):
 X,Y,q=(w[k] for k in ('X','Y','q'));M=X*Y
 states=[sum(1<<i for i in p) for p in combinations(range(M),n)];st=np.array(states,dtype=np.int64);loc={s:i for i,s in enumerate(states)}
 d=sum(v*(2*((st>>i)&1)-1)*(2*((st>>j)&1)-1) for i,j,v in w['zz'])
 # Sequential annihilate then create independent CAR sign.
 row=list(range(len(st)));col=row.copy();val=list(d)
 for i,j,v in w['hop']:
  assert abs(i%X-j%X)+abs(i//X-j//X)==1
  for t in np.flatnonzero(((st>>i)^(st>>j))&1):
   s=states[t];a,b=(i,j) if (s>>j)&1 else (j,i)
   sign=(-1)**((s&((1<<b)-1)).bit_count());s^=1<<b;sign*=(-1)**((s&((1<<a)-1)).bit_count());s|=1<<a
   row.append(loc[s]);col.append(t);val.append(-4*v*sign)
 A=coo_matrix((np.array(val,dtype=np.int64),(row,col)),shape=(len(st),len(st))).tocsr();A.eliminate_zeros()
 assert (A-A.T).nnz==0
 return A,states,loc
def signed_map(states,loc,perm):
 out=[];sg=[]
 for s in states:
  p=[perm[i] for i in range(len(perm)) if s>>i&1];t=sum(1<<i for i in p);out.append(loc[t]);sg.append((-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p))))
 return np.array(out),np.array(sg,dtype=np.int64)
def blocks(w,A,states,loc):
 X,Y=w['X'],w['Y'];M=X*Y;d=len(states)
 maps=[signed_map(states,loc,[(i//X if not fy else Y-1-i//X)*X+(i%X if not fx else X-1-i%X) for i in range(M)]) for fy,fx in product(range(2),repeat=2)]
 # Verify on full signed Fock space that these are commuting, involutive
 # permutation symmetries of actual integer matrix (not merely orbit sums).
 one=np.arange(d);m1,s1=maps[1];m2,s2=maps[2];m3,s3=maps[3]
 assert np.array_equal(m1[m2],m3) and np.array_equal(s2*s1[m2],s3)
 assert np.array_equal(m2[m1],m3) and np.array_equal(s1*s2[m1],s3)
 for m,s in maps:
  assert np.array_equal(m[m],one) and np.all(s*s[m]==1)
  D=diags(s,format='csr',dtype=np.int64);assert (D@A[m,:][:,m]@D-A).nnz==0
 total=0
 for cy,cx in product((-1,1),repeat=2):
  chars=[1,cx,cy,cx*cy];visited=set();rr=[];cc=[];vv=[];lens=[]
  for i in range(d):
   if i in visited:continue
   orbit={};valid=True
   for (m,s),c in zip(maps,chars):
    j=int(m[i]);v=int(s[i])*c
    if j in orbit and orbit[j]!=v:valid=False
    orbit[j]=v
   visited.update(orbit)
   if not valid:continue
   for j,v in orbit.items():rr.append(j);cc.append(len(lens));vv.append(v)
   lens.append(len(orbit))
  if not lens:continue
  total+=len(lens);P=coo_matrix((np.array(vv,dtype=np.int64),(rr,cc)),shape=(d,len(lens))).tocsr()
  assert (P.T@P-diags(lens,dtype=np.int64)).nnz==0
  C=(P.T@A@P).tocsr();yield C,np.array(lens,dtype=np.int64)
 assert total==d
def exact_psd(C,lens,b):
 # M is an integer matrix. Cholesky only supplies integer Gram candidate.
 # Reserve eigenvalue safety margin through chosen b and strict diagonal dominance.
 n=len(lens);A=C.toarray();A[np.diag_indices(n)]-=b*lens
 scale=10000
 norm0=int(np.max(abs(A)));scale=min(scale,int(np.sqrt((2**51-1)/max(norm0,1)))); assert norm0*scale**2<2**52
 R=np.rint(cholesky(A.astype(float)-1000*np.eye(n),lower=True,check_finite=False)*scale).astype(np.int64)
 maxr=int(abs(R).max());assert maxr**2<2**53
 sums=np.zeros(n,dtype=np.int64)
 for j in range(0,n,128):
  rj=R[:,j:j+128];assert maxr**2*128<2**62
  sums+=np.sum(rj*rj,axis=1,dtype=np.int64);assert int(sums.max())<2**53
 norm=int(sums.max())
 # exact double GEMM: every partial sum of products <= max squared row norm
 # by Cauchy-Schwarz, each product and partial sum integral and <2**53.
 r=R.astype(float);G=(r@r.T).astype(np.int64);D=A*scale**2-G
 assert np.array_equal(D,D.T)
 assert int(abs(D).max())*n<2**62
 margin=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1,dtype=np.int64)))
 assert margin>0,(n,b,margin)
 return margin
def verify(path,fixed=None):
 w=json.load(open(path));X,Y,V,q,Q,alpha=(w[k] for k in ('X','Y','V','q','Q','alpha'));M=X*Y;assert 0<=alpha<=q
 coverage(w)
 # Particle-hole symmetry: c_i -> (-1)^(x+y)c_i^dagger leaves all
 # nearest-neighbor real hopping unchanged, and ZZ products unchanged.
 B=[];maxblock=0;minmargin=10**30; fixedB=None if fixed is None else json.loads(fixed['exact_B'])
 for n in range(M//2+1):
  H,st,loc=hamiltonian(w,n);local=[]
  for C,lens in blocks(w,H,st,loc):
   d=len(lens);maxblock=max(maxblock,d);s=diags(1/np.sqrt(lens));a=s@C@s
   # Average of exact projection yields same spectrum with normalized column basis.
   if fixedB is not None:
    b=fixedB[n];margin=exact_psd(C,lens,b)
   else:
    e=float(a[0,0]) if d==1 else eigsh(a,k=1,which='SA',tol=1e-9,return_eigenvectors=False)[0]
    b=floor(e)-2000 # integer safety reserve
    try:margin=exact_psd(C,lens,b)
    except AssertionError:
     b-=5000;margin=exact_psd(C,lens,b)
   minmargin=min(minmargin,margin);local.append(b)
  B.append(min(local));print('sector',n,'dimension',len(st),'b',B[-1], 'blocks',len(local),flush=True)
 K=sum(sorted(-2*(a+b) for a,b in product([F(1),F(707107,10**6),F(0),-F(707106,10**6),F(-1),-F(707106,10**6),F(0),F(707107,10**6)],repeat=2))[:N])/S
 assert F(707106,10**6)**2<F(1,2)<F(707107,10**6)**2
 e=F(min(B),2*q*Q)+(1-F(alpha,q))*K+F(V,2);E=e*S
 key=f'tV/square_64_P_32_{V}';r=meta[key];assert r['n']==S and r['boundary']=='P' and r['params']['Nf']==32 and F(str(r['params']['V']))==V
 c=r['best']['variational'];old=prior[key]
 if fixed is not None:assert E==F(fixed['total_lower']) and e==F(fixed['site_lower']) and B==fixedB
 print('CERTIFIED',key, X,Y,'site',e,float(e),'total',E,'prior',float(old/S),'relgap gain',float((E-old)/(F(str(c['energy']))-old)),'margin',minmargin,'maxblock',maxblock,flush=True)
 return {'id':key,'shape':f'{X}x{Y}','total_lower':str(E),'site_lower':str(e),'old_total_lower':str(old),'variational_total':c['energy'],'variational_verified':c['verified'],'exact_B':B,'minimum_gram_margin':minmargin,'max_projected_dim':maxblock,'source_blob_sha':r['sha'],'weight_file':str(path)}
if __name__=='__main__':
 if sys.argv[1]=='replay':
  for table in ('verified_4x3.csv','verified_4x4.csv'):
   for r in csv.DictReader(open(table)):
    verify(Path(r['weight_file']),r)
  print('FIXED EXACT REPLAY PASS; peak RSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
 else:
  rows=[verify(Path(p)) for p in sys.argv[1:]]
  with open('verified_'+rows[0]['shape']+'.csv','w') as f:w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
