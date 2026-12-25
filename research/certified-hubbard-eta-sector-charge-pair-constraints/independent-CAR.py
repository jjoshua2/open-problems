from collections import defaultdict
from itertools import product
def add(dst,src,factor=1):
 for z,v in src.items():dst[z]+=v*factor
 return {z:x for z,x in dst.items()if x}
def op(z,m,create):
 if bool(z>>m&1)==create:return None
 return z^(1<<m),(-1)**(z&((1<<m)-1)).bit_count()
def seq(z,ops):
 v=1
 for m,c in ops:
  q=op(z,m,c)
  if q is None:return None
  z,s=q;v*=s
 return z,v
# use site-interleaved Fock convention, unlike author
for L,W in [(2,2),(2,3)]:
 V=L*W;edges=[(a,b)for a in range(V)for b in range(a+1,V)if abs(a//W-b//W)+abs(a%W-b%W)==1]
 def H(z,U):
  q=defaultdict(int);d=sum((z>>(2*i)&3)==3 for i in range(V));q[z]=U*d
  for i,j in edges:
   for a,b in [(i,j),(j,i)]:
    for s in [0,1]:
     r=seq(z,[(2*b+s,False),(2*a+s,True)])
     if r:q[r[0]]-=r[1]
  return {z:x for z,x in q.items()if x}
 def eta(z,plus):
  q=defaultdict(int)
  for i in range(V):
   r=seq(z,[(2*i+1,True),(2*i,True)]if plus else [(2*i,False),(2*i+1,False)])
   if r:q[r[0]]+=r[1]*(-1)**(i//W+i%W)
  return dict(q)
 def compose(f,g,z):
  q=defaultdict(int)
  for x,c in g(z).items():
   for y,d in f(x).items():q[y]+=c*d
  return {y:v for y,v in q.items()if v}
 def comm(f,g,z):return add(defaultdict(int,compose(f,g,z)),compose(g,f,z),-1)
 e=lambda z:eta(z,False);ep=lambda z:eta(z,True)
 for z in range(1<<(2*V)):
  Ne=z.bit_count();r=comm(ep,e,z);assert r==({z:Ne-V}if Ne!=V else {})
  q=comm(lambda x:H(x,0),e,z);assert not q
  for U in [2,4,6,8,12]:
   q=comm(lambda x:H(x,U),e,z);assert q=={y:-U*v for y,v in e(z).items()}
  # independent PH: construct transformation by annihilating occupied source modes from full vacuum,
  # each source constituent creation maps to sublattice sign annihilation; reverse order of occupied modes.
  def ph(z):
   ops=[(m,False)for m in range(2*V-1,-1,-1)if z>>m&1]
   x,s=seq((1<<(2*V))-1,ops);s*=(-1)**sum((m//2//W+m//2%W)for m,_ in ops)
   return x,s
  p,s=ph(z)
  assert p.bit_count()==2*V-Ne
  hc=H(p,8);v={y:s*c for y,c in hc.items()}
  q=defaultdict(int)
  for x,c in H(z,8).items():
   y,t=ph(x);q[y]+=c*t
  q[p]+=s*8*(V-Ne)
  assert {y:c for y,c in q.items()if c}==v
 print('PASS exact independent interleaved CAR, [H,eta-], SU2 and PH columns',L,W,1<<(2*V),flush=True)
