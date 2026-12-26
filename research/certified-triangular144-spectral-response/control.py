from pauli import geometry,real_modes,build
from collections import defaultdict
pts,E,inc=geometry(12)
def run(mode):
 C,S=real_modes(pts,mode);N=len(pts)
 A,words=build(mode,return_words=True)
 def step(v,op):
  r=defaultdict(int)
  for t,c in v.items():
   if not c:continue
   edges=set();s=t
   while s:
    i=(s&-s).bit_length()-1;s^=1<<i;edges.update(inc[i])
   nopp=0
   for i,j in edges:
    a,b=1-2*(t>>i&1),1-2*(t>>j&1)
    if a==b:continue
    nopp+=1;u=t^(1<<i)^(1<<j)
    if op=='H':r[u]+=2*c
    else:
     f=C if op=='C' else S
     r[u]+=c*(f[i]-f[j])*(a-b)
   if op=='H':r[t]+=c*(len(E)-2*nopp)
  return {s:c for s,c in r.items()if c}
 # Two rank2 basis columns, one wraps both coordinates, exact actual 144 geometry.
 for t in [(1<<0)|(1<<143),(1<<13)|(1<<84)]:
  rhs=defaultdict(int)
  for op,weight in [('C',1),('S',3)]:
   if mode=='M' and op=='S':continue
   for order,scale in [('H'+op+op,weight),(op+op+'H',weight),(op+'H'+op,-2*weight)]:
    a={t:1}
    for b in order:a=step(a,b)
    for s,c in a.items():rhs[s]+=scale*c
  rhs={s:c for s,c in rhs.items()if c}
  lhs=defaultdict(int)
  for p,co in words.items():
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
  assert lhs==rhs,(mode,t,len(lhs),len(rhs))
  print('exact actual144 rank2 column',mode,hex(t),len(lhs),flush=True)
if __name__=='__main__':
 run('K');run('M')
