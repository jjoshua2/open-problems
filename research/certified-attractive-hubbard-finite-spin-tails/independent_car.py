from itertools import combinations,product
from collections import defaultdict
from fractions import Fraction as F
import json,base64,zlib,struct,hashlib
def action(t,m,create):
 bit=(t>>m)&1
 if bit==create:return None
 return t^(1<<m),(-1)**((t&((1<<m)-1)).bit_count())
def hop(t,i,j):
 a=action(t,j,False)
 if not a:return None
 b=action(a[0],i,True)
 if not b:return None
 return b[0],a[1]*b[1]
def Hcol(t,N,E,u,center=0):
 a,b=t&((1<<N)-1),t>>N
 c=defaultdict(int);c[t]=u*(a&b).bit_count()+center
 for i,j in E:
  for k in [0,N]:
   for d,e in [(i+k,j+k),(j+k,i+k)]:
    z=hop(t,d,e)
    if z:c[z[0]]-=z[1]
 return {t:c for t,c in c.items()if c}
def tiles():
 E=[(i,j)for i in range(8)for j in range(i+1,8)if abs(i//4-j//4)+abs(i%4-j%4)==1]
 assert len(E)==10
 for r in json.load(open('tile_witnesses.json')):
  raw=zlib.decompress(base64.b64decode(r['armor']));assert hashlib.sha256(raw).hexdigest()==r['sha256']
  q=struct.unpack('<'+'i'*(len(raw)//4),raw);p,u=r['p'],r['u']
  w=[sum(1<<i for i in c)for c in combinations(range(8),p)]
  states=[a|(b<<8)for a,b in product(w,repeat=2)];assert len(states)==len(q)
  ix={t:i for i,t in enumerate(states)}
  norm=sum(v*v for v in q)
  # full directed CAR sum, not the author's undirected ×2 optimization.
  num=sum(q[i]*sum(c*q[ix[k]]for k,c in Hcol(t,8,E,-u,u*p).items())for i,t in enumerate(states))
  assert norm==r['norm'] and num==r['num'] and F(num,norm)==F(r['E'])
  print('tile directed CAR exact',u,p,norm,num,flush=True)
def PH():
 # Different full Fock control: 2×3 open, up PH generated from product of all
 # six up Majoranas; extra up mode gauge (-1) for eta=+1.
 N=6;E=[(i,j)for i in range(N)for j in range(i+1,N)if abs(i//3-j//3)+abs(i%3-j%3)==1]
 G=sum(1<<i for i in range(N)if ((i//3+i%3)&1)==0)
 def ph(t):
  sign=1
  for j in range(N):
   sign*=(-1)**((t&((1<<j)-1)).bit_count());t^=1<<j
  sign*=(-1)**((t&G).bit_count())
  return t,sign
 # verify exact signed transform for literal annihilation/creation all modes.
 for t in range(1<<(2*N)):
  v,s=ph(t)
  for m in range(2*N):
   a=action(t,m,False);b=action(v,m,m<N)
   if a is None:assert b is None;continue
   w,c=ph(a[0]);eta=(-1)**((m//3+m%3)&1)if m<N else 1
   assert b and b[0]==w and a[1]*c==s*b[1]*eta
  for u in (4,8):
   bd=(t>>N).bit_count()
   A={ph(w)[0]:c*ph(w)[1]for w,c in Hcol(t,N,E,-u).items()}
   B={w:c*s for w,c in Hcol(v,N,E,u,-u*bd).items()}
   assert A==B
 print('literal selective PH all 4096×12 mode columns and 8192 Hamiltonian columns PASS',flush=True)
 # SU2 ladder commutation via actual spin CAR.
 def Splus(t):
  c={}
  for i in range(N):
   z=hop(t,i,N+i)
   if z:c[z[0]]=z[1]
  return c
 for t in range(1<<(2*N)):
  for u in (-8,-4,4,8):
   a=defaultdict(int);b=defaultdict(int)
   for w,c in Hcol(t,N,E,u).items():
    for z,d in Splus(w).items():a[z]+=c*d
   for w,c in Splus(t).items():
    for z,d in Hcol(w,N,E,u).items():b[z]+=c*d
   assert {z:c for z,c in a.items()if c}=={z:c for z,c in b.items()if c}
 print('literal SU2 S+ commutation all 16384 columns PASS; adjoint gives S-',flush=True)
if __name__=='__main__':tiles();PH()
