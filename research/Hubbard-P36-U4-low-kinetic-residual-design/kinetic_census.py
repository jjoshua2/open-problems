# Candidate-free combinatorial census; no q, residual, Hamiltonian action or score.
from collections import defaultdict
z=(2,1,-1,-2,-1,1)
D=[defaultdict(int) for _ in range(19)]
D[0][(0,0,0)]=1
for i in range(36):
 e=-z[i//6]-z[i%6]
 for n in range(min(18,i+1),0,-1):
  for (k,x,y),v in list(D[n-1].items()):
   D[n][(k+e,(x+i//6)%6,(y+i%6)%6)]+=v
m=D[18]
H=defaultdict(int)
for (k,x,y),v in m.items():
 for l in range(-28,29):
  H[k+l]+=v*m.get((l,(-x)%6,(-y)%6),0)
a=0
for k in sorted(H):
 a+=H[k]
 if k<=-42:print(k,H[k],a)
assert sum(H[k] for k in H if k<=-50)==83419432
