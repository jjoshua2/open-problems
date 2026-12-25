import numpy as np,json,sys,itertools as it
from fractions import Fraction as F
I=np.eye(8,dtype=np.int64)
def P(a,b):
 A=np.zeros_like(I)
 for w in range(8):
  v=w^((1<<a)|(1<<b)) if ((w>>a)^(w>>b))&1 else w;A[v,w]=1
 return A
J=P(0,1)@P(1,2)-P(1,2)@P(0,1);K=sum(2*P(a,b)-I for a,b in it.combinations(range(3),2))
assert np.array_equal(-2*J@J,3*I-K)
# mean over exactly 4N oriented elementary triangle triples: each NN appears 4, NNN twice.
from collections import Counter
E=Counter()
for x,y in it.product(range(8),repeat=2):
 a,b,c,d=(x,y),((x+1)%8,y),(x,(y+1)%8),((x+1)%8,(y+1)%8)
 for t in [(a,b,d),(a,d,c),(a,b,c),(b,d,c)]:
  for i,j in it.combinations(t,2):E[frozenset((i,j))]+=1
assert Counter(E.values())=={4:128,2:128}
inp=json.load(sys.stdin);d=inp['upper'];U={F(r['instance'].split('_')[-1]):F(r['U']) for r in d['rows'] if r['instance'].split('_')[-1] in ['0.5','0.52','0.55']}
U[F(3,5)]=F(-468234878935,10**12);assert F(d['NN'])+F(3,5)*F(d['NNN'])<=U[F(3,5)]
L0=F(-506367385731,10**12);L65=F(-511159962745,10**12)
out=[]
for j,u in U.items():
 for T in [F(0),F(1,10),F(1,2),F(1)]:
  # Gibbs e<=U+.7T by S<=Nlog2<.7N; larger J lower true floor on all density matrices
  e=u+F(7,10)*T;D=max(F(-3,2),(L65-e)/(F(13,20)-j))
  e0=e-(j-F(1,2))*D;lo=max(F(0),(3-4*e0)/32);hi=(3-4*L0)/32
  assert lo<=hi
  out.append(dict(j=str(j),T=str(T),local_square_lower=str(lo),local_square_upper=str(hi),lower_dec=float(lo),upper_dec=float(hi)))
print(json.dumps(out))
