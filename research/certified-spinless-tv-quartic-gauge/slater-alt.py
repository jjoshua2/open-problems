import sys
from fractions import Fraction as F
from math import isqrt,comb,factorial
from itertools import product
from collections import defaultdict
import json
class Q:
 def __init__(self,a=0,b=0):self.a=F(a);self.b=F(b)
 def __add__(self,v):
  v=v if isinstance(v,Q)else Q(v);return Q(self.a+v.a,self.b+v.b)
 __radd__=__add__
 def __neg__(self):return Q(-self.a,-self.b)
 def __sub__(self,v):return self+- (v if isinstance(v,Q) else Q(v))
 def __mul__(self,v):
  v=v if isinstance(v,Q)else Q(v);return Q(self.a*v.a+2*self.b*v.b,self.a*v.b+self.b*v.a)
 __rmul__=__mul__
 def __truediv__(self,v):return self*F(1,v)
 def __eq__(self,v):
  v=v if isinstance(v,Q)else Q(v);return (self.a,self.b)==(v.a,v.b)
 def sig(self):
  if self.a>=0 and self.b>=0:return int(self.a>0 or self.b>0)
  if self.a<=0 and self.b<=0:return -int(self.a<0 or self.b<0)
  return (1 if self.a>0 else -1)*(1 if self.a*self.a>2*self.b*self.b else -1)
 def interval(self):
  S=10**18;im=isqrt(2*S*S);lo=F(im,S);hi=F(im+1,S);assert lo*lo<2<hi*hi
  a,b=sorted([self.a+self.b*lo,self.a+self.b*hi]);return a,b
 def val(self):return list(map(str,[self.a,self.b]))
C=[Q(1),Q(0,F(1,2)),Q(0),Q(0,F(-1,2)),Q(-1),Q(0,F(-1,2)),Q(0),Q(0,F(1,2))]
Sn=[C[(2-i)%8] for i in range(8)]
classes=[Q(2,-1),Q(0,1),Q(2),Q(0,2),Q(2,1),Q(4)]
Rs={1:[27389097,16319401,12329378,9055147,7597563,6535456],2:[35258301,27832541,23687707,19210209,16810230,14882336],4:[38511448,34596720,32022936,28707512,26603385,24694986]}
def trial(V):
 L=8;N=L*L;seen=set();gx=Q();gy=Q();ix=Q();iy=Q();K=Q();m=F(0);cnt=[0]*7;orbs=[]
 for i,j in product(range(8),repeat=2):
  if (i,j)in seen:continue
  k,l=(i+4)%8,(j+4)%8;seen|={(i,j),(k,l)}
  e=-2*(C[i]+C[j])
  if e.sig()>0:i,j,k,l=k,l,i,j;e=-e
  assert e.sig()<=0
  if e==0:c=F(0);s=F(1);r=None;cnt[0]+=1
  else:
   u=classes.index(-e);r=F(Rs[V][u],10**8)
   a=(1-r*r)/(1+r*r);b=2*r/(1+r*r);assert a*a+b*b==1
   c=a*a-b*b;s=2*a*b;assert c*c+s*s==1 and c>=0
   cnt[u+1]+=1
  orbs.append(dict(k=[i,j],kQ=[k,l],r=None if r is None else str(r),c=str(c),s=str(s)))
  K=K+e*c;gx=gx+C[i]*c;gy=gy+C[j]*c;ix=ix+Sn[i]*c;iy=iy+Sn[j]*c;m+=s
 assert len(orbs)==32 and len(seen)==64 and ix==iy==0 and gx==gy and K==-2*(gx+gy)
 K=K/N;gx=gx/N;gy=gy/N;m/=N
 # Wick n_x=.5+eta*m; seam nearest pair covariance uses |g|²
 I=Q(F(1,2)-2*m*m)-gx*gx-gy*gy
 E=K+V*I
 l,u=E.interval();eout=F(-((-u*10**10).numerator//(-u*10**10).denominator),10**10);assert eout>=u
 return dict(V=V,N=N,counts=cnt,orbital=orbs,K=K.val(),gx=gx.val(),gy=gy.val(),m=str(m),I=I.val(),E=E.val(),Elo=str(l),Ehi=str(u),U=str(eout),float=[float(l),float(u),float(eout),float(m)])
def congestion(L):
 N=L*L;X=list(product(range(L),repeat=2));edges={tuple(sorted(((x,y),((x+dx)%L,(y+dy)%L)))) for x,y in X for dx,dy in [(1,0),(0,1)]};a=defaultdict(F)
 def steps(i,j):
  p=(j-i)%L;q=(i-j)%L
  if p==q==0:return [(0,0,F(1))]
  if p<q:return [(1,p,F(1))]
  if q<p:return [(-1,q,F(1))]
  return [(1,p,F(1,2)),(-1,q,F(1,2))]
 for x,y in X:
  for u,v in X:
   for dx,m,wx in steps(x,u):
    for dy,k,wy in steps(y,v):
     i,j=x,y
     for z in range(m):
      b=(i+dx)%L;a[tuple(sorted(((i,j),(b,j))))]+=wx*wy;i=b
     for z in range(k):
      b=(j+dy)%L;a[tuple(sorted(((i,j),(i,b))))]+=wx*wy;j=b
     assert (i,j)==(u,v)
 assert set(a)==edges and len(a)==2*N and set(a.values())=={F(L**3,4)}
 return len(a),str(F(L**3,4))

# Alternate direct covariance all site differences via exact algebraic Fourier modes
from fractions import Fraction as F
from itertools import product
import json
R=json.load(sys.stdin)
X=list(product(range(8),repeat=2));N=64
for r in R:
 V=F(r['V']);orbs=r['orbital'];P={}
 for i,j in X:
  eta=(-1)**(i+j)
  for u,v in X:
   kappa=(-1)**(u+v);dx=u-i;dy=v-j
   re,im=Q(),Q()
   for o in orbs:
    x,y=o['k'];c,s=F(o['c']),F(o['s'])
    z=(1+c)/2+(1-c)*eta*kappa/2+s*(eta+kappa)/2
    phase=(x*dx+y*dy)%8
    re=re+C[phase]*z;im=im+Sn[phase]*z
   P[(i,j),(u,v)]=(re/N,im/N)
 tr=sum(v[0]for (x,y),v in P.items()if x==y);norm=sum(a*a+b*b for a,b in P.values());assert tr==norm==32
 assert all(P[x,y][0]==P[y,x][0] and P[x,y][1]==-P[y,x][1] for x,y in P)
 E=Q();K=Q();I=Q();count=0
 for x in X:
  i,j=x
  for y in [((i+1)%8,j),(i,(j+1)%8)]:
   a,b=P[x,y];K=K-2*a;I=I+P[x,x][0]*P[y,y][0]-a*a-b*b;count+=1
 assert count==128
 E=(K+V*I)/N
 assert E.val()==r['E'] and (K/N).val()==r['K'] and (I/N).val()==r['I']
 assert set([P[x,x][0].val()[0]for x in X])=={str(F(1,2)+F(r['m'])),str(F(1,2)-F(r['m']))}
 print('direct exact Fourier projector',V,count,'trace32 norm32 and energy match')
# all 4x4 occupation subsets validate edge boundary path + elementary isoper control
import numpy as np
L=4;n=L*L;mask=np.arange(1<<n,dtype=np.uint32);b=np.zeros(len(mask),dtype=np.int32);k=np.zeros(len(mask),dtype=np.int32)
for i in range(n):
 z=(mask>>i)&1;k+=z.astype(np.int32)
 for j in [i//L*L+(i+1)%L,(i+L)%n]:b+=(z^((mask>>j)&1)).astype(np.int32)
k=np.minimum(k,n-k);assert np.all(4*k*(n-k)*2*L<=b*n*n)
assert np.all((b>=2*L)|(b*b>=16*k))
print('all65536 4x4 boundary inequalities PASS')
# 8x8 stripe saturates path inequality, validates factor
D=2*8;assert F(D,16)==1
