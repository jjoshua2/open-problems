import json,zlib,base64,hashlib,struct
from fractions import Fraction as F
from itertools import product,combinations
from functools import lru_cache
import numpy as np
D=json.load(open('trial12.json'));S=list(map(tuple,D['S']));N=12
raw=zlib.decompress(base64.b64decode(D['half']));assert hashlib.sha256(raw).hexdigest()==D['decoded_half_sha256']
half=list(struct.unpack('<'+str(len(raw)//2)+'h',raw))
W=sorted(sum(1<<i for i in a)for a in combinations(range(12),6))
# reverse bit coordinate order; rebuild spin amplitudes rather than destination gather.
rev=lambda x:int(format(x,'012b')[::-1],2)
p=np.zeros(4096,np.int64)
for w,a in zip(W,half+[D['sgn']*x for x in half[::-1]]):p[rev(w)]=a
def edge(P,Q):
 x,y=P;a,b=Q;dx,dy=x-a,y-b
 return dx*dx+dy*dy==2 or (dx*dx+dy*dy==4 and x%2==1 and y%2==1 and a%2==1 and b%2==1 and (x+1)//4==(a+1)//4 and (y+1)//4==(b+1)//4)
E=[(i,j)for i,j in combinations(range(N),2)if edge(S[i],S[j])];assert len(E)==18
bits=np.arange(4096,dtype=np.int64)
def op(a,i,k):
 m=1<<(11-i); spin=1-2*((bits&m)!=0)
 b=np.zeros_like(a)
 if k==0:b[bits^m]=a
 elif k==1:b[bits^m]=-spin*a # iY |0> = - |1>, |1>=+|0>
 elif k==2:b=spin*a
 return b
def Hlocal(a):
 b=np.zeros_like(a)
 for i,j in E:
  mi=1<<(11-i);mj=1<<(11-j)
  d=((bits&mi)!=0)!=((bits&mj)!=0);sgn=1-2*d
  b+=sgn*a;b[bits^mi^mj]+=2*d*a
 return b
def dot(a,b):return sum(int(x)*int(y)for x,y in zip(a,b))
norm=dot(p,p);h0=dot(p,Hlocal(p))
r=json.load(open('trial_rows.json'));assert norm==r['norm'] and h0==r['Hraw']
@lru_cache(None)
def v(a):
 return p if a is None else op(p,*a)
@lru_cache(None)
def g(a,b):return dot(v(a),v(b))
@lru_cache(None)
def H(a,b):return dot(v(a),Hlocal(v(b)))
@lru_cache(None)
def P(a,b,c):return dot(v(a),op(v(b),*c))
def mult(a):
 z=1
 for x in a:z*=x
 return z
def solve(shifts,interfaces,include_double=False):
 q=len(shifts);sites=[[(x+dx,y+dy)for x,y in S]for dx,dy in shifts]
 seam={}
 for a,b in combinations(range(q),2):
  pairs=[(i,j)for i,x in enumerate(sites[a])for j,y in enumerate(sites[b])if edge(x,y)]
  if pairs:seam[a,b]=pairs
 assert set(seam)==set(interfaces)
 def terms(ab):
  a,b=ab
  out=[]
  for i,j in seam[ab]:
   for k in range(3):
    w=[None]*q;w[a]=(i,k);w[b]=(j,k)
    out.append((1 if k!=1 else -1,tuple(w)))
  return out
 basis=[[(1,tuple([None]*q))]]+[terms(e)for e in interfaces]
 if include_double:
  a,b=basis[1],basis[2]
  assert interfaces[:2]==[(0,1),(2,3)]
  basis.append([(c*d,tuple(x or y for x,y in zip(A,B)))for(c,A),(d,B)in product(a,b)])
 seamops=[(a,b,i,j,k,1 if k!=1 else -1)for(a,b),es in seam.items()for i,j in es for k in range(3)]
 G=[];M=[]
 for X in basis:
  gr=[];hr=[]
  for Y in basis:
   tg=th=0
   for(c,A),(d,B)in product(X,Y):
    gg=[g(a,b)for a,b in zip(A,B)]
    tg+=c*d*mult(gg)
    # no assumed vanishing cross terms: every local and intertile raw Hamiltonian term included.
    th+=c*d*sum(H(A[k],B[k])*mult(gg[l]for l in range(q)if l!=k)for k in range(q))
    for a,b,i,j,k,s in seamops:th+=c*d*s*P(A[a],B[a],(i,k))*P(A[b],B[b],(j,k))*mult(gg[l]for l in range(q)if l not in [a,b])
   gr.append(tg);hr.append(th)
  G.append(gr);M.append(hr)
 return G,M,seam
for shift,name in [((0,4),'seam_vertical_rows.json'),((8,0),'seam_rows.json')]:
 G,H0,seam=solve([(0,0),shift],[(0,1)])
 R=json.load(open(name))[0]
 assert G==R['G'] and H0==R['H']
 print('PASS independent complete raw24',shift,flush=True)
G,H0,seam=solve([(0,0),(8,0),(0,4),(8,4)],[(0,1),(2,3),(0,2),(1,3)],True)
R=json.load(open('double_rows.json'))
assert [[F(w,norm**4)for w in row]for row in G]==[[F(w)for w in row]for row in R['G']]
assert [[F(w,norm**4)for w in row]for row in H0]==[[F(w)for w in row]for row in R['H']]
print('PASS all36 exact 48-site norm/H entries with every local/seam term independently contracted',flush=True)
