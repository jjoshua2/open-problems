from fractions import Fraction as F
from itertools import combinations,product
from collections import defaultdict
def op(x,i,dag):
 on=(x>>i)&1
 if on==dag:return None
 return x^(1<<i),(-1)**((x&((1<<i)-1)).bit_count())
def mon(x,ops):
 s=1
 for i,d in reversed(ops):
  a=op(x,i,d)
  if a is None:return None
  x,z=a;s*=z
 return x,s
def mask(s):return sum(1<<i for i in s)
def falling(n,k):
 z=1
 for t in range(k):z*=n-t
 return z
for N,E,h,p in [(6,[(i,i+1)for i in range(6)if i%3<2]+[(i,i+3)for i in range(3)],2,2),(9,[(i,(i//3)*3+(i%3+1)%3)for i in range(9)]+[(i,(i+3)%9)for i in range(9)],3,3)]:
 J=F(2,5);assert N-h==2*p
 for holes in combinations(range(N),h):
  H=set(holes);occ=set(range(N))-H;n=len(occ);degree={i:0 for i in occ};A=0;hop=0;eo=0
  for i,j in E:
   if i in H and j in H:A+=1
   elif i in occ and j in occ:degree[i]+=1;degree[j]+=1;eo+=1
   else:hop+=1
  C=sum(d*(d-1)//2 for d in degree.values());D=eo*(eo-1)//2-C
  sp1=eo*F(p*p,falling(n,2));sp2=sp1+2*(C*F(p*p*(p-1),2*falling(n,3))+D*F(p*p*(p-1)**2,falling(n,4)))
  d1=d2=F(0);ct=0
  for up in combinations(sorted(occ),p):
   U=set(up);Dn=occ-U;x=mask(U)|(mask(Dn)<<N);row=defaultdict(F)
   for i,j in E:
    for si in (0,N):
     for a,b in [(i,j),(j,i)]:
      y=mon(x,[(a+si,1),(b+si,0)])
      if y is not None:
       z,s=y
       if (z&((1<<N)-1))&(z>>N):continue
       row[z]-=s
    if (i in U and j in Dn)or(j in U and i in Dn):
     row[x]-=J/2
     # S_i^+ S_j^- + S_i^- S_j^+ in literal fermions; only valid orientation survives
     for a,b in [(i,j),(j,i)]:
      y=mon(x,[(a,1),(a+N,0),(b+N,1),(b,0)])
      if y is not None:row[y[0]]+=J*y[1]/2
   d1+=row[x];d2+=sum(v*v for v in row.values());ct+=1
  assert d1/ct==-J*sp1 and d2/ct==hop+J*J*sp2,(N,holes,d1/ct,d2/ct,hop+J*J*sp2)
 print("literal full projected spin-mask H/H² PASS",N,"h",h,"masks",__import__('math').comb(N,h),"states",__import__('math').comb(N,h)*__import__('math').comb(N-h,p))
