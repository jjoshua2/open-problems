import itertools,math,json,numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import cg,eigsh
S=600
MU=-600 # -1 particles
def block(W,u,d,M,R):
 L=len(W);n=u+d;states=[(a,b)for a in range(1<<L)for b in range(1<<L)if a.bit_count()==u and b.bit_count()==d];D=len(states);ix={x:i for i,x in enumerate(states)};P=(M+1)**L;ph=list(itertools.product(range(M+1),repeat=L));px={x:i for i,x in enumerate(ph)};N=D*P
 occ=[];hops=[]
 for a,b in states:
  occ.append([((a>>i)&1)+((b>>i)&1)for i in range(L)])
  H=[]
  for j in range(L-1):
   k=3<<j
   if (a&k).bit_count()==1:H.append(ix[(a^k,b)])
   if (b&k).bit_count()==1:H.append(ix[(a,b^k)])
  hops.append(H)
 rr=[];cc=[];vv=[];rhs=[];fac=[]
 for e in range(D):
  for m in ph:
   i=e*P+px[m];diag=sum(w*k for w,k in zip(W,m))-MU*n
   for j,k in enumerate(m):
    if k==M:diag-=W[j]*occ[e][j]*R
   rr.append(i);cc.append(i);vv.append(diag/S)
   for h in hops[e]:rr.append(i);cc.append(h*P+px[m]);vv.append(-.5)
   for j,k in enumerate(m):
    m2=list(m)
    for a in [-1,1]:
     if 0<=k+a<=M and occ[e][j]:
      m2[j]=k+a;rr.append(i);cc.append(e*P+px[tuple(m2)]);vv.append(-W[j]*occ[e][j]*math.sqrt(k+(a>0))/S)
   fact=math.sqrt(math.prod(math.factorial(k)for k in m));fac.append(fact);rhs.append(R**sum(m)/fact)
 A=coo_matrix((vv,(rr,cc)),shape=(N,N)).tocsr();assert (A-A.T).nnz==0
 rhs=np.array(rhs);rhs/=max(rhs)
 x,info=cg(A,rhs,rtol=1e-12,maxiter=3000)
 if info or min(x)<=0:return {'fail':'solve','info':info,'minx':float(min(x))}
 q0=x*np.array(fac);q=[max(1,round(float(t/max(q0))*10**14))for t in q0]
 bad=0;worst=None;ratio=1e20
 for e in range(D):
  for m in itertools.product(range(M+2),repeat=L):
   z=tuple(min(k,M)for k in m);i=e*P+px[z];v=q[i];res=(sum(w*k for w,k in zip(W,m))-MU*n)*v
   for h in hops[e]:res-=S//2*q[h*P+px[z]]
   for j,k in enumerate(m):
    g=W[j]*occ[e][j]
    if k>=M:res-=g*R*v
    else:
     z2=list(z);z2[j]+=1;res-=g*q[e*P+px[tuple(z2)]]
    if k>M:
     assert g*k%R==0
     res-=g*k//R*v
    elif k:
     z2=list(z);z2[j]-=1;res-=g*k*q[e*P+px[tuple(z2)]]
   ratio=min(ratio,res/v)
   if res<0:bad+=1;worst=(e,m,res/v)
 return dict(bad=bad,worst=worst,margin=ratio,rows=D*(M+2)**L,dim=N,q=q if not bad else [],qmin=min(q),qmax=max(q))


import gzip,base64,struct
for W in [[228,144],[228,144,228]]:
 for u,d in [(0,1),(0,2),(1,1),(1,2),(2,2)]:
  z=block(W,u,d,10,2)
  if z.get('bad',1):raise RuntimeError(str({k:v for k,v in z.items()if k!='q'}))
  q=z['q'];raw=struct.pack('<'+'Q'*len(q),*q)
  armor=base64.b64encode(gzip.compress(raw,mtime=0)).decode();parts=[armor[i:i+10000]for i in range(0,len(armor),10000)]
  for i,p in enumerate(parts):
   print('CHUNK',len(W),u,d,i,len(parts),p,flush=True);input()
  print('DONE_BLOCK',len(W),u,d,len(q),z['rows'],z['margin'],flush=True)
print('FINAL_PASS',flush=True)
