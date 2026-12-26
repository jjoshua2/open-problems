import itertools,math,json,numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import cg
from fractions import Fraction as F
# label,U,w,g_upper,a,mid,L3 floor,L2 floor,tail R
P=[
 ['u04g05','0.4','0.5','0.5','0.5','0.75','-0.425','-0.26',2],
 ['u04g061','0.4','0.5','0.612373','0.8','0.85','-0.635','-0.365',3],
 ['u08g059','0.8','0.5','0.591609','0.6','0.77','-0.503','-0.305',3],
 ['u0025g035','0.025','0.5','0.353554','0.31','0.73','-0.275','-0.18',2],
 ['u1w5','1','5','2.236068','0.84','0.68','-0.84','-0.56',1]]
def build(param,L,u,d,M):
 _,U,w,g,a,mid,l3,l2,R=param;U,w,g,a,mid,l3,l2=map(F,(U,w,g,a,mid,l3,l2));mu=U/2-2*g*g/w;W=[(1-mid)/2,mid,(1-mid)/2][:L];ell=l3 if L==3 else l2
 # Convert coefficients to one exact integer scale, including R denominator.
 coeff=[*map(lambda x:x*w,W),*map(lambda x:x*g,W),*map(lambda x:x*U,W),*map(lambda x:x*mu,W),a/2,ell]
 S=math.lcm(*(x.denominator for x in coeff))*R
 ww=[int(x*w*S)for x in W];gg=[int(x*g*S)for x in W];uu=[int(x*U*S)for x in W];mm=[int(x*mu*S)for x in W];hop=int(a/2*S);l=int(ell*S)
 assert all(F(x,S)==y for x,y in zip(ww+gg+uu+mm+[hop,l],coeff))
 assert all(wi*R>=2*gi for wi,gi in zip(ww,gg))
 st=[(x,y)for x in range(1<<L)for y in range(1<<L)if x.bit_count()==u and y.bit_count()==d];D=len(st);idx={x:i for i,x in enumerate(st)};P=(M+1)**L;ph=list(itertools.product(range(M+1),repeat=L));px={x:i for i,x in enumerate(ph)}
 occ=[];hops=[];ed=[]
 for x,y in st:
  ns=[((x>>j)&1)+((y>>j)&1)for j in range(L)];ds=[((x>>j)&1)*((y>>j)&1)for j in range(L)];occ.append(ns);ed.append(sum(uu[j]*ds[j]-mm[j]*ns[j]for j in range(L)))
  H=[]
  for j in range(L-1):
   k=3<<j
   if (x&k).bit_count()==1:H.append(idx[(x^k,y)])
   if (y&k).bit_count()==1:H.append(idx[(x,y^k)])
  hops.append(H)
 return S,ww,gg,hop,l,ed,st,occ,hops,ph,px,R
def block(param,L,u,d,M,scale=10**16):
 S,ww,gg,hop,l,ed,st,occ,hops,ph,px,R=build(param,L,u,d,M);D=len(st);P=len(ph);N=D*P
 rr=[];cc=[];vv=[];rhs=[];fac=[]
 for e in range(D):
  for m in ph:
   i=e*P+px[m];diag=sum(w*k for w,k in zip(ww,m))+ed[e]-l
   for j,k in enumerate(m):
    if k==M:diag-=gg[j]*occ[e][j]*R
   rr.append(i);cc.append(i);vv.append(diag/S)
   for h in hops[e]:rr.append(i);cc.append(h*P+px[m]);vv.append(-hop/S)
   for j,k in enumerate(m):
    m2=list(m)
    for a in [-1,1]:
     if 0<=k+a<=M and occ[e][j]:
      m2[j]=k+a;rr.append(i);cc.append(e*P+px[tuple(m2)]);vv.append(-gg[j]*occ[e][j]*math.sqrt(k+(a>0))/S)
   fact=math.sqrt(math.prod(math.factorial(k)for k in m));fac.append(fact);rhs.append(R**sum(m)/fact)
 A=coo_matrix((vv,(rr,cc)),shape=(N,N)).tocsr();assert (A-A.T).nnz==0
 rhs=np.array(rhs);rhs/=max(rhs);x,info=cg(A,rhs,rtol=1e-12,maxiter=3000)
 if info or min(x)<=0:return {'fail':'solve','info':info,'minx':float(min(x))}
 q0=x*np.array(fac);q=[max(1,round(float(t/max(q0))*scale))for t in q0]
 bad=0;minimum=None
 for e in range(D):
  for m in itertools.product(range(M+2),repeat=L):
   z=tuple(min(k,M)for k in m);i=e*P+px[z];v=q[i];row=R*(sum(w*k for w,k in zip(ww,m))+ed[e]-l)*v
   row-=R*hop*sum(q[h*P+px[z]]for h in hops[e])
   for j,k in enumerate(m):
    g=gg[j]*occ[e][j]
    if k>=M:row-=R*g*R*v
    else:
     z2=list(z);z2[j]+=1;row-=R*g*q[e*P+px[tuple(z2)]]
    if k>M:row-=g*k*v
    elif k:
     z2=list(z);z2[j]-=1;row-=R*g*k*q[e*P+px[tuple(z2)]]
   if minimum is None or row*minimum[1]<minimum[0]*v:minimum=(row,v)
   if row<0:bad+=1
 return dict(bad=bad,margin=str(F(minimum[0],minimum[1]*S*R)),rows=D*(M+2)**L,dim=N,q=q if not bad else [],qmin=min(q),qmax=max(q))

import gzip,base64,struct
for param in P[:3]:
 for L,u,d in [(2,0,1),(2,1,1),(3,0,1),(3,0,2),(3,1,1),(3,1,2)]:
  for M in [10,12,14,16]:
   z=block(param,L,u,d,M)
   print('PILOT',param[0],L,u,d,M,{k:v for k,v in z.items()if k!='q'},flush=True)
   if not z.get('bad',1):break
  else:raise RuntimeError('no exact witness')
  q=z['q'];raw=struct.pack('<'+'Q'*len(q),*q);armor=base64.b64encode(gzip.compress(raw,mtime=0)).decode();parts=[armor[i:i+18000]for i in range(0,len(armor),18000)]
  for i,p in enumerate(parts):
   print('CHUNK',param[0],L,u,d,M,i,len(parts),p,flush=True);input()
  print('DONE_BLOCK',param[0],L,u,d,M,len(q),z['rows'],z['margin'],flush=True)
print('FINAL_PASS',flush=True)
