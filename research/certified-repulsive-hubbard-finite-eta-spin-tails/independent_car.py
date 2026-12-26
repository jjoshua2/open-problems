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
import ast
def Qdata():
 tree=ast.parse(open('verify.py').read())
 return next(ast.literal_eval(x.value)for x in tree.body if isinstance(x,ast.Assign)and any(isinstance(t,ast.Name)and t.id=='Q'for t in x.targets))
def tiles():
 E=[(i,j)for i in range(8)for j in range(i+1,8)if abs(i//4-j//4)+abs(i%4-j%4)==1]
 assert len(E)==10
 for r in Qdata():
  raw=zlib.decompress(base64.b64decode(r['armor']));assert hashlib.sha256(raw).hexdigest()==r['sha256']
  q=struct.unpack('<'+'i'*(len(raw)//4),raw);p,u=r['p'],r['u']
  w=[sum(1<<i for i in c)for c in combinations(range(8),p)]
  states=[a|(b<<8)for a,b in product(w,repeat=2)];assert len(states)==len(q)
  ix={t:i for i,t in enumerate(states)}
  norm=sum(v*v for v in q);num=sum(q[i]*sum(c*q[ix[k]]for k,c in Hcol(t,8,E,u).items())for i,t in enumerate(states))
  assert norm==r['norm'] and num==r['num'] and F(num,norm)==F(r['energy'])
  print('tile full directed CAR',u,p,norm,num,flush=True)
def PHeta():
 N=6;E=[(i,j)for i in range(N)for j in range(i+1,N)if abs(i//3-j//3)+abs(i%3-j%3)==1]
 G=sum(1<<i for i in range(N)if ((i//3+i%3)&1)==0)
 def ph(t):
  sign=1
  for j in range(N):
   sign*=(-1)**((t&((1<<j)-1)).bit_count());t^=1<<j
  sign*=(-1)**((t&G).bit_count())
  return t,sign
 def ep(t):
  a={}
  for i in range(N):
   z=action(t,N+i,True)
   if z:
    w=action(z[0],i,True)
    if w:a[w[0]]=w[1]*z[1]*((-1)**((i//3+i%3)&1))
  return a
 def sm(t):
  a={}
  for i in range(N):
   z=hop(t,N+i,i)
   if z:a[z[0]]=-z[1]
  return a
 for t in range(1<<(2*N)):
  v,s=ph(t)
  assert {ph(w)[0]:c*ph(w)[1]for w,c in ep(t).items()}=={w:c*s for w,c in sm(v).items()}
  for u in [2,4,6,8]:
   A={ph(w)[0]:c*ph(w)[1]for w,c in Hcol(t,N,E,u,-F(u*t.bit_count(),2)).items()}
   B={w:c*s for w,c in Hcol(v,N,E,-u,F(u*(v.bit_count()-N),2)).items()}
   assert A==B
   aa=defaultdict(int);bb=defaultdict(int)
   for w,c in Hcol(t,N,E,u,-F(u*t.bit_count(),2)).items():
    for z,k in ep(w).items():aa[z]+=c*k
   for w,c in ep(t).items():
    for z,k in Hcol(w,N,E,u,-F(u*w.bit_count(),2)).items():bb[z]+=c*k
   assert {k:v for k,v in aa.items()if v}=={k:v for k,v in bb.items()if v}
 print('independent signed PH eta+→−S− on 4096 basis states; centered Hamiltonian and eta commutator all16384 each PASS',flush=True)
if __name__=='__main__':tiles();PHeta()
