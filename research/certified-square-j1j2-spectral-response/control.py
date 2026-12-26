from pauli import build
from moment import geometry
from collections import defaultdict
def run(mode,jnum,jden):
 pts,E=geometry();N=len(pts);f=[(-1)**(x+(y if mode=='Q' else 0))for x,y in pts]
 def step(v,op):
  r=defaultdict(int)
  for s,c in v.items():
   if not c:continue
   for i,j,k in E:
    a,b=1-2*(s>>i&1),1-2*(s>>j&1);w=jnum if k else jden
    if op=='H':
     r[s]+=w*c*a*b
     if a!=b:r[s^(1<<i)^(1<<j)]+=2*w*c
    elif a!=b and f[i]!=f[j]:r[s^(1<<i)^(1<<j)]+=w*c*f[i]*(a-b)
  return {s:c for s,c in r.items()if c}
 _,_,words=build(mode,return_words=True)
 # finite actual graph, arbitrary basis test columns. Two balanced patterns
 states=[sum(1<<i for i,(x,y) in enumerate(pts) if (x+y)%2==0),sum(1<<i for i,(x,y) in enumerate(pts) if x%2==0)]
 for t in states:
  v={t:1};rhs=defaultdict(int)
  for order,scale in [('HCC',1),('CCH',1),('CHC',-2)]:
   a=v
   for op in order:a=step(a,op)
   for s,c in a.items():rhs[s]+=scale*c
  rhs={s:c for s,c in rhs.items()if c}
  lhs=defaultdict(int)
  for p,a in words.items():
   co=sum(c*jnum**k*jden**(3-k)for k,c in enumerate(a))
   if not co:continue
   s=t;phase=0
   for i,k in p:
    b=t>>i&1
    if k==3:phase+=2*b
    else:
     s^=1<<i
     if k==2:phase+=1+2*b
   assert phase%2==0
   lhs[s]+=co*(-1 if phase%4==2 else 1)
  lhs={s:c for s,c in lhs.items()if c}
  assert lhs==rhs,(mode,t,len(lhs),len(rhs),len(set(lhs.items())^set(rhs.items())))
  print('full 64-site column exact',mode,jnum,jden,hex(t),len(lhs),flush=True)
if __name__=='__main__':
 run('Q',1,2);run('stripe',1,1)
