"""Reusable exact linked-cumulant kernel; only rational graph algebra.
Scores P0/P3/P4 are ranking heuristics, NOT certified entropy deficits.
Input edge weights already normalized by exact global cover incidence.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json
def score_graph(n,edges,L):
 J={tuple(sorted((i,j))):F(w)for i,j,w in edges}
 assert len(J)==len(edges) and all(0<=i<j<n and w>0 for (i,j),w in J.items())
 adj=[{}for _ in range(n)]
 for (i,j),w in J.items():adj[i][j]=w;adj[j][i]=w
 s2=sum(w*w for w in J.values());s3=sum(w**3 for w in J.values());s4=sum(w**4 for w in J.values())
 adj4=sum(a*a*b*b for D in adj for a,b in combinations(D.values(),2))
 t3=t4=F(0);cy4=F(0)
 for i in range(n):
  for j,k in combinations(sorted(x for x in adj[i] if x>i),2):
   a,b=adj[i][j],adj[i][k]
   if k in adj[j]:
    c=adj[j][k];t3+=a*b*c;t4+=a*b*c*(a+b+c)
   for c in set(adj[j])&set(adj[k]):
    if c>i:cy4+=a*b*adj[j][c]*adj[k][c]
 m2=F(3,16)*s2;m3=-F(3,32)*s3+F(9,32)*t3
 k4=-F(3,128)*s4-F(3,32)*adj4-F(3,32)*t4+F(9,32)*cy4
 L=F(L);beta=-n*L/m2;P0=n*L*L/(2*m2);P3=P0+beta**3*m3/(6*n);P4=P3-beta**4*k4/(24*n)
 return dict(m2=m2,m3=m3,k4=k4,beta0=beta,P0=P0,P3=P3,P4=P4)
if __name__=='__main__':
 P=Path(__file__).parent
 for fn in ('predictions.json','square_predictions.json'):
  for r in json.load(open(P/fn)):
   o=score_graph(r['n'],r['edges'],r['L']);m2,m3,m4=map(F,r['moments'])
   assert (o['m2'],o['m3'],o['k4'])==(m2,m3,m4-3*m2*m2)
   assert abs(float(o['P0'])-r['P0'])<1e-12
   if 'P4' in r:assert abs(float(o['P4'])-r['P4'])<1e-12
 print('PASS exact sparse graph-only scores matching all36 independent Pauli moment rows')
