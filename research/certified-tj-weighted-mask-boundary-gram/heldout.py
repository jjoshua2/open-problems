from itertools import combinations,product
from collections import defaultdict,Counter
from fractions import Fraction as F
def run(X,Y,h,a,b,k):
 V=X*Y;m=(1<<V)-1;n=(V-h)//2;assert 2*n==V-h
 E=[(i,j)for i,j in combinations(range(V),2)if min(abs(i%X-j%X),X-abs(i%X-j%X))+min(abs(i//X-j//X),Y-abs(i//X-j//X))==1]
 windows=[sum(1<<(((x+i)%X)+X*((y+j)%Y))for i in range(w)for j in range(z))for w,z in {(a,b),(b,a)}if w<=X and z<=Y for x,y in product(range(X),range(Y))]
 P={sum(1<<i for i in p)for p in combinations(range(V),h)if any((sum(1<<i for i in p)&w).bit_count()>=k for w in windows)}
 w={p:1+(p%17)for p in P}
 Q=defaultdict(set)
 for p in P:
  for i,j in E:
   if ((p>>i)^(p>>j))&1:
    q=p^(1<<i)^(1<<j)
    if q not in P:Q[q].add(p)
 Gw=Counter()
 for q,ps in Q.items():
  s=sum(w[p]for p in ps)
  for p in ps:Gw[p]+=s
 def holes(s):return m^((s&m)|(s>>V))
 full={}
 for p in P:
  occ=[i for i in range(V)if not(p>>i)&1]
  for upsites in combinations(occ,n):
   u=sum(1<<i for i in upsites);d=(m^p)^u;full[u|(d<<V)]=p
 assert len(full)==len(P)*len(list(combinations(range(V-h),n)))
 Qf=defaultdict(dict);signs=Counter()
 def sg(s,i):return (-1)**((s&((1<<i)-1)).bit_count())
 for s,p in full.items():
  for i,j in E:
   for (x,y) in ((i,j),(j,i)):
    if not ((p>>y)&1 and not((p>>x)&1)):continue
    spin=0 if s>>x&1 else V
    assert s>>(x+spin)&1 and not(s>>(y+spin)&1)
    u=s^(1<<(x+spin));amp=-sg(s,x+spin)*sg(u,y+spin);q=u^(1<<(y+spin))
    qmask=holes(q)
    if qmask in P:continue
    assert q not in full and s not in Qf[q]
    Qf[q][s]=amp;signs[amp]+=1
 Gf=Counter()
 for q,ps in Qf.items():
  qmask=holes(q)
  assert qmask in Q and {full[s]for s in ps}==Q[qmask] and len(ps)==len(Q[qmask])
  qw=sum(w[full[s]]*abs(c)for s,c in ps.items())
  for s,c in ps.items():Gf[s]+=abs(c)*qw
 assert all(Gf[s]==Gw[p]for s,p in full.items())
 assert len(Qf)==len(Q)*len(list(combinations(range(V-h),n)))
 print("heldout",X,Y,h,a,b,k,"P",len(P),"Q",len(Q),"fullP",len(full),"fullQ",len(Qf),"signs",dict(signs),"max ratio",str(max(F(Gw[p],w[p])for p in P)),flush=True)
run(3,3,3,1,3,3)
run(3,3,3,2,2,3)
run(4,3,2,1,2,2)
