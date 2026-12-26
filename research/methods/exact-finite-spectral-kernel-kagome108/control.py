from tests import kagome,root3
from spectral_kernel import moment_cap
from collections import defaultdict
def run():
 pts,g=kagome();N=g.n;E=[(i,j)for i,j,w in g.edges];inc=[[]for _ in pts]
 for i,j in E:inc[i].append((i,j));inc[j].append((i,j))
 for name,mode in [('Gamma_color',root3((0,2,1)[s]for x,y,s in pts)),('K_color',root3(x-y+(0,2,1)[s]for x,y,s in pts)),('K_uniform',root3(x-y for x,y,s in pts))]:
  result,words=moment_cap(g,mode,True)
  C,R=[v for scale,v in mode.components]
  assert result['den']==256*N
  def step(v,op):
   out=defaultdict(int)
   for t,c in v.items():
    if not c:continue
    ed=set();s=t
    while s:
     i=(s&-s).bit_length()-1;s^=1<<i;ed.update(inc[i])
    n=0
    for i,j in ed:
     a,b=1-2*(t>>i&1),1-2*(t>>j&1)
     if a==b:continue
     n+=1;u=t^(1<<i)^(1<<j)
     if op=='H':out[u]+=2*c
     else:
      f=C if op=='C'else R;out[u]+=c*(f[i]-f[j])*(a-b)
    if op=='H':out[t]+=c*(len(E)-2*n)
   return {t:c for t,c in out.items()if c}
  for t in [(1<<0)|(1<<(N-1)),(1<<17)|(1<<62)]:
   rhs=defaultdict(int)
   for op,w in [('C',1),('R',3)]:
    for order,sign in [('H'+op+op,w),(op+op+'H',w),(op+'H'+op,-2*w)]:
     a={t:1}
     for b in order:a=step(a,b)
     for s,c in a.items():rhs[s]+=c*sign
   lhs=defaultdict(int)
   for p,co in words.items():
    s=t;phase=0
    for i,k in p:
     b=t>>i&1
     if k==3:phase+=2*b
     else:
      s^=1<<i
      if k==2:phase+=1+2*b
    assert phase%2==0;lhs[s]+=co*(-1 if phase%4==2 else 1)
   assert {s:c for s,c in lhs.items()if c}=={s:c for s,c in rhs.items()if c}
   print('actual108 literal spin column exact',name,hex(t),len([v for v in lhs.values()if v]),flush=True)
if __name__=='__main__':run()
