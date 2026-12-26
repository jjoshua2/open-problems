import json,sys
from fractions import Fraction as F
from itertools import product,combinations
L=6;N=36;NF=13;ks=list(product(range(L),repeat=2));ix={k:i for i,k in enumerate(ks)};cos=[2,1,-1,-2,-1,1]
eps=[-cos[x]-cos[y]for x,y in ks]
def move(i,q,sg=1):
 x,y=ks[i];u,v=q;return ix[((x+sg*u)%L,(y+sg*v)%L)]
def ann(s,i):
 if not(s>>i&1):return None
 return s^(1<<i),(-1)**((s&((1<<i)-1)).bit_count())
def cre(s,i):
 if s>>i&1:return None
 return s|(1<<i),(-1)**((s&((1<<i)-1)).bit_count())
def ci_check(row):
 B=row['basis'];v=row['q'];assert len(B)==len(v)==len(set(B)) and all(s.bit_count()==NF and s<(1<<N)for s in B)
 mp=dict(zip(B,v));norm=sum(c*c for c in v);T=D=0
 # ordered incoming pair i<j, all q transfers, direct literal CAR quartic. ordered-pair symmetry cancels 1/2.
 for s,c in mp.items():
  if not c:continue
  o=[i for i in range(N)if s>>i&1];T+=N*sum(eps[i]for i in o)*c*c
  for i,j in combinations(o,2):
   u,sg=ann(s,i);u,sg2=ann(u,j);sg*=sg2
   for q in ks:
    w=cos[q[0]]+cos[q[1]]
    if not w:continue
    a,b=move(i,q),move(j,q,-1)
    z=cre(u,b)
    if z is None:continue
    r,sg1=z;z=cre(r,a)
    if z is None:continue
    t,sg2=z
    if t in mp:D+=c*mp[t]*sg*sg1*sg2*w
 assert str(norm)==row['norm'] and str(T)==row['Kscaled'] and str(D)==row['Iscaled']
 U=(T+F(row['V'])*D)/(N*N*norm);assert U==F(row['U'])
 print('CI exact ordered-q CAR',row['V'],len(B),float(U),flush=True)
def product_check(row):
 edges=set()
 for x,y in product(range(6),repeat=2):
  i=x+6*y
  for u,v in ((1,0),(0,1)):edges.add(tuple(sorted((i,(x+u)%6+6*((y+v)%6)))))
 own={i:(t,j)for t,T in enumerate(row['tiles'])for j,i in enumerate(T['tile'])}
 assert len(own)==36 and sum(T['n']for T in row['tiles'])==13
 d={};K=D=F(0);internal=0
 for t,T in enumerate(row['tiles']):
  st=[sum(1<<i for i in p)for p in combinations(range(9),T['n'])];q=T['q'];norm=sum(x*x for x in q);assert norm==int(T['norm'])
  mp=dict(zip(st,q));k=c=0
  E=[(i,j)for i,j in edges if own[i][0]==own[j][0]==t];internal+=len(E);assert len(E)==12
  for i,j in E:
   a,b=own[i][1],own[j][1]
   for s,v in mp.items():
    c+=v*v*int(s>>a&1)*int(s>>b&1)
    for u,w in [(a,b),(b,a)]:
     x=ann(s,u)
     if x is None:continue
     r,sg=x;x=cre(r,w)
     if x is None:continue
     r,sg2=x;k-=v*mp[r]*sg*sg2
  dn=[F(sum(v*v for s,v in mp.items()if s>>j&1),norm)for j in range(9)]
  assert dn==list(map(F,T['density'])) and F(k,norm)==F(T['K']) and F(c,norm)==F(T['D'])
  K+=F(k,norm);D+=F(c,norm)
  for j,i in enumerate(T['tile']):d[i]=dn[j]
 assert internal==48
 outer=[(a,b)for a,b in edges if own[a][0]!=own[b][0]];assert len(outer)==24
 D+=sum(d[i]*d[j]for i,j in outer);U=(K+row['V']*D)/36
 assert U==F(row['U']) and K/36==F(row['K']) and D/36==F(row['C'])
 print('product exact geometry all72 bonds and literal CAR',float(U),flush=True)
if __name__=='__main__':
 for r in json.load(open(sys.argv[1])):ci_check(r)
 product_check(json.load(open(sys.argv[2])))
